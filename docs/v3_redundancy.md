# Redundant walks in short-read assembly

This comparison measures how filtering redundant walks affects catalog
size and recovery in paired short-read assembly. The baseline is Mintx
0.7.0 at commit `3e7c5f80d2973567cbbc503eec5ee535e6487dc7`. The updated
assembler also reports version 0.7.0. The [per-catalog measurements](evidence/v3_redundancy.tsv)
label the two locked release builds `baseline` and `updated`. The
[provenance record](evidence/v3_redundancy.json) identifies each build
by its source and binary SHA-256 digests.

The historical [Phase 1 panel](phase1_completeness.md) explains the
question. Over eight eukaryotes the archived 0.3.11 full catalog had
24,962 matches but 304,394 records, 89,066 partials and 11.39% mean
bi90 F1. TransLiG had 17,878 matches and 12.25% F1. Several full bacterial
catalogs had both strong CDS recovery and many duplicated complete markers.
This experiment reassembles four eukaryotic and four bacterial libraries
with both builds. It cannot establish a new eight-species ranking or a
win over TransLiG.

## Results

Full eukaryotic bi90 F1 rose in every library, by 0.20 percentage points
on average. There were 3,264 fewer records (2.44%) and 1,088 fewer
partials (2.90%) at a cost of 12 one-to-one matches (0.13%). Bacterial
output shrank by 27.7% in bases with identical sets of recovered CDS.
The effect on bacterial duplicate markers was smaller, down 4.3%.

The narrower checks became the defaults for paired short reads because
the F1 gains were consistent, the full catalogs retained their complete-marker
and short-target counts in every sample, and representatives improved
overall. The losses matter for discovery. Use `--keep-short-fragments`
for a sensitivity comparison where rare alternatives are important.
That switch also changes older filters, retries and representative ranking,
so it cannot isolate the effect of any one new rule.

Each pair reads **baseline → updated**. The **All** rows sum counts across
libraries, including marker calls. F1 is the unweighted mean of library
percentages. Short hits are to eligible targets below 500 nt in eukaryotes
and CDS below 300 nt in bacteria. C includes D.

### Eukaryotes · full

| Sample | Records | Partial | Matches | F1 % | Short hits | C | D |
|---|---:|---:|---:|---:|---:|---:|---:|
| Naegleria | 34968 → 34043 | 7077 → 6852 | 3800 → 3798 | 16.460 → 16.788 | 97 → 97 | 91 → 91 | 59 → 57 |
| Salpingoeca | 27085 → 26383 | 11538 → 11300 | 1582 → 1581 | 8.447 → 8.602 | 8 → 8 | 104 → 104 | 32 → 31 |
| Emiliania | 49084 → 48220 | 7619 → 7445 | 1730 → 1728 | 4.832 → 4.886 | 24 → 24 | 83 → 83 | 58 → 58 |
| Dictyostelium | 22569 → 21796 | 11234 → 10783 | 2069 → 2062 | 12.786 → 13.054 | 88 → 88 | 75 → 75 | 13 → 11 |
| All | 133706 → 130442 | 37468 → 36380 | 9181 → 9169 | 10.631 → 10.833 | 217 → 217 | 353 → 353 | 162 → 157 |

### Eukaryotes · representatives

| Sample | Records | Partial | Matches | F1 % | Short hits | C | D |
|---|---:|---:|---:|---:|---:|---:|---:|
| Naegleria | 17958 → 17801 | 4293 → 4228 | 3618 → 3620 | 24.813 → 24.961 | 86 → 87 | 89 → 89 | 1 → 1 |
| Salpingoeca | 20875 → 20477 | 9618 → 9490 | 1457 → 1456 | 9.325 → 9.439 | 8 → 8 | 104 → 104 | 2 → 2 |
| Emiliania | 30852 → 30578 | 5253 → 5193 | 1358 → 1360 | 5.089 → 5.123 | 20 → 20 | 83 → 83 | 1 → 1 |
| Dictyostelium | 17744 → 17357 | 9748 → 9492 | 1978 → 1978 | 14.365 → 14.570 | 83 → 83 | 75 → 75 | 0 → 0 |
| All | 87429 → 86213 | 28912 → 28403 | 8411 → 8414 | 13.398 → 13.523 | 197 → 198 | 351 → 351 | 4 → 4 |

The eukaryotic audit counted 1,691 additional incomplete walks, 513 exact
containments and 1,057 weak variants. Each full catalog lost one to seven
matches. The largest loss was in the held-out Dictyostelium library,
which also shed the most partials (451). Naegleria still produced over
twice as many records as the archived TransLiG run (16,434) and remained
below its 24.00% F1. The new checks cannot detect a partial in the absence of
an assembled witness or convincing evidence for extension.

Both full sets had 13,528 outputs below 300 nt. The short-target check
counted only 217 matches among 6,311 eligible short RNAs. Equal counts
cannot establish that exactly the same RNAs matched or that sensitivity
on short transcripts is good. Representatives gained three matches overall
but lost one in Salpingoeca. Eukaryotic chimera candidates went from 616
to 609 in full catalogs and from 293 to 294 in representatives.

### Bacteria · full

| Sample | Records | CDS | Short hits | C | D |
|---|---:|---:|---:|---:|---:|
| E. coli | 10919 → 9172 | 3926 → 3926 | 395 → 395 | 111 → 111 | 86 → 74 |
| B. subtilis | 3840 → 3507 | 3157 → 3157 | 422 → 422 | 110 → 110 | 100 → 100 |
| Synechocystis | 15254 → 14588 | 2169 → 2169 | 296 → 296 | 100 → 100 | 77 → 75 |
| Streptomyces | 12501 → 9770 | 6460 → 6460 | 481 → 481 | 110 → 110 | 106 → 104 |
| All | 42514 → 37037 | 15712 → 15712 | 1594 → 1594 | 431 → 431 | 369 → 353 |

### Bacteria · representatives

| Sample | Records | CDS | Short hits | C | D |
|---|---:|---:|---:|---:|---:|
| E. coli | 9022 → 7767 | 3734 → 3888 | 374 → 390 | 106 → 109 | 36 → 34 |
| B. subtilis | 2024 → 1847 | 3002 → 3152 | 400 → 421 | 109 → 109 | 45 → 48 |
| Synechocystis | 13951 → 13418 | 2124 → 2161 | 291 → 295 | 100 → 100 | 69 → 71 |
| Streptomyces | 4872 → 3594 | 6203 → 6423 | 465 → 476 | 105 → 110 | 45 → 31 |
| All | 29869 → 26626 | 15063 → 15624 | 1530 → 1582 | 420 → 428 | 195 → 184 |

The four bacterial full catalogs lost 5,477 records (12.9%) and
45,291,659 bases (27.7%). Just 33 walks passed exact containment.
The 5,444 locally weak variants account for the remaining 45,166,827
bases removed. All four recovered-CDS ID digests matched across builds.
These were the same 15,712 of 17,808 eligible CDS, including 1,594 under
300 nt. Both full sets had 9,072 outputs under 300 nt.

Full bacterial D fell by 16 of 369 calls, 12 of them in E. coli. It
remains high, especially in B. subtilis where it did not move. Near-copy
removal leaves overlapping operon fragments that differ at both ends.
There is no evidence here that dropping such walks would be safe.

The length-first representatives recovered 561 more CDS in total,
including 52 more short CDS. The gain occurred in every bacterium.
Representative D rose in B. subtilis and Synechocystis despite falling
overall. Group counts, representative IDs and group abundance can change.
The full catalog still recovered 88 more CDS than the new representatives.
Bacterial chimera candidates fell from 13 to 11 in full catalogs and from
12 to 5 in representatives.

### Paired repeats

| Sample | Run | Wall seconds | Max RSS MiB | Inference seconds |
|---|---|---:|---:|---:|
| Naegleria | SRR32097004 | 17.87 → 20.09 | 672.4 → 613.9 | 4.82 → 5.13 |
| E. coli | SRR32251897 | 64.46 → 60.95 | 1144.9 → 1000.5 | 29.48 → 29.24 |
| Salpingoeca | SRR9945457 | 11.87 → 11.14 | 554.5 → 557.0 | 2.09 → 1.88 |
| B. subtilis | DRR191208 | 43.51 → 45.29 | 1396.6 → 1444.0 | 5.75 → 6.48 |
| Emiliania | SRR10584696 | 14.81 → 16.77 | 642.9 → 643.4 | 2.17 → 4.95 |
| Synechocystis | SRR14352896 | 32.67 → 29.70 | 807.9 → 808.1 | 6.08 → 3.23 |
| Streptomyces | SRR24874357 | 12.32 → 13.33 | 644.3 → 640.3 | 3.46 → 3.11 |
| Dictyostelium | SRR31059543 | 13.22 → 15.57 | 929.2 → 982.2 | 1.63 → 1.30 |

The first batches totaled 124.73 → 342.57 seconds under very different
load. In the paired repeats the totals were 210.74 → 212.83 seconds
(+1.0%), including 130.16 → 133.58 seconds for graph construction and
55.48 → 55.32 for inference. Peak RSS across these pairs was
1,396.6 → 1,444.0 MiB (+3.4%), both in B. subtilis. Individual wall times
changed by as much as +17.8% in Dictyostelium, where inference was faster.

The two libraries with the largest absolute differences in inference time
underwent a second paired run in reverse order (`recheck_` in the TSV).
In Emiliania, inference took 3.47 → 2.01 seconds and wall time was
13.30 → 9.65 seconds. In Synechocystis, inference took 1.91 → 1.49 seconds
and wall time was 20.26 → 12.75 seconds. The change in Emiliania reversed
sign. Graph construction alone varied by 6.92 seconds within the
Synechocystis recheck. These observations cannot establish a speedup or
exclude small regressions. All 16 paired repeats and four rechecks
reproduced the first run's full and representative FASTAs, group map and
confidence table by SHA-256.

### Independent Arabidopsis validation

Three paired Arabidopsis libraries (SRR5285482, SRR11214545 and SRR15294172)
were used in earlier experiments but played no role in tuning these rules.
They are separate from the eight-species panel. Both source digests
matched the benchmark. For each library, both mates and the Salmon file
matched the hashes in [recovery_inputs.tsv](evidence/recovery_inputs.tsv).
All three baseline full FASTA SHA-256 digests matched the values in
`docs/evidence/recovery_validation.tsv`.

Both builds used the default short-read settings with four threads and
`--representatives`, `--representative-map`, `--filtered` and `--report`.
`one_to_one_recovery.py` and `transcript_output.py` scored the same
minimap2 2.31-r1302 RNA alignments against targets with Salmon expression
of at least 1 TPM. The bi95 threshold requires at least 95% coverage on
both sides. The union90 count includes targets for which qualifying
alignments together cover at least 90% of the target length.

Pairs show **baseline → updated**. Counts are sums across the three
libraries. F1 is the unweighted mean of their percentages.

| Metric | Full | Representatives |
|---|---:|---:|
| Records | 61404 → 60975 | 52200 → 52132 |
| Partial | 49126 → 48799 | 43311 → 43270 |
| bi90 one-to-one matches | 3314 → 3311 | 3012 → 3015 |
| Mean bi90 F1 (%) | 5.2251 → 5.2380 | 5.1275 → 5.1369 |
| bi95 one-to-one matches | 1046 → 1046 | 939 → 941 |
| One-to-one matches at 1 ≤ TPM < 5 | 78 → 78 | 72 → 72 |
| union90 | 4305 → 4299 | 4035 → 4039 |

Mean F1 rose in both catalogs, but the full catalog lost three bi90 matches
and six union90 targets. Equal low-expression counts do not rule out
sensitivity losses for individual transcripts.

## Diagnosis and choices

The initial traversal seeds uncovered segments. A new seed can therefore
add thousands of already assembled bases around one short alternative.
Simplification already tests tips, low-fraction edges and short bubbles.
It caps removal by absolute support, and a further fork can break the
simple bubble test. Shared deep flanks can give a weak branch high mean
transcript depth.

The analysis examined GFA paths on both strands of the baseline assemblies
from five million read pairs. The initial prefix test had already rejected
223 Naegleria and 109 E. coli walks. It requires two links to each of the
last two segments and runs before rescue. Among the surviving walks, only
207 and 18, respectively, formed contiguous paths inside another walk,
including single segments. In contrast, 1,120 Naegleria
walks had 61–100 bases of private graph span entirely inside shared flanks
at mean private depth one. In E. coli, 854 walks had 32–60 private bases
inside shared flanks at depth above 20. These counts use segment occurrence
in the full catalog, with graph span equal to segment length minus k.
They motivated comparing alternatives locally. They do not identify
which sequence is biologically correct.

The following rules apply to paired short reads without long reads or
`--keep-short-fragments`. They use the graph, fragment counts and spelled
sequences alone. The original prefix, isolated-fragment, shallow-walk,
weak-tail and rescue rules remain in place.

1. **Continuation.** The old intermediate-length test skips well-covered
   walks. In eukaryotes check an additional window starting at the existing
   short cutoff T, ending before T plus one mean read length and still
   bounded by 2T and half the longest segment. At least four fragments and
   90% of the terminal votes must continue through that end. A specific
   outgoing segment needs four links from the end and two from the preceding
   segment. This requires a multi-segment walk. The existing vote limit for
   weak tails applies. Count these rejections as `incomplete` before minor-arm
   retry. A link from each segment need not come from the same fragment.
2. **Containment.** After phasing, splice rescue and minor-arm retry, before
   either ORF pass, consider walks of at least 300 nt by decreasing length,
   then mass, then original order. Use the longest segment as an anchor
   (last on a tie). Index only segments used as anchors, with up to eight
   retained placements per segment. Derive the ungapped alignment from the
   shared handle, its orientation and the actual graph or bridge overlaps.
   Compare every base across the candidate. An exact match is `contained`.
   A repeat or an unshared anchor can hide a real containment. A discarded
   path cannot eliminate another one. Rescue additions are witnesses only.
3. **Weak alternatives.** For a nonidentical match, require equal lengths
   in eukaryotes. Require at least 99% identity over the entire candidate,
   with all substitutions in one window of at most 2k bases. There is no
   gapped alignment. Every candidate segment intersecting that interval
   must span at most 3k + 16 graph bases. Compare the lowest depth on the
   witness interval, rounded down, to each overlapping candidate segment
   depth rounded up. Require a twofold advantage against one fragment,
   threefold against two and, only in prokaryotes, twentyfold against more
   than two. Zero fragment votes give no decision. Above eight differences
   every affected candidate segment must have just one fragment vote.
   Count a rejection as `weak_variant`. A genuine rare strain, allele or
   transcript end can still be lost. No read-based check can label every
   such case definitively.
4. **Output.** Preserve traversal order among survivors. Assign IDs
   only after filtering and ORF inference. GFA segments remain available.
   Paths, confidence rows, groups, quantification and marker assessment
   use the resulting catalog. The optional filtered FASTA follows the
   existing audit contract. Rejection counts are counts of candidates,
   so they need not equal the net change after retries and ORF additions.
5. **Bacterial representatives.** A high-ranking ORF on a shorter walk
   can displace other coding regions on the same polycistronic transcript.
   Rank by length first for these prokaryotic libraries, with the existing
   ORF, depth and input-order tie breaks. Retain the direct overlap,
   orientation, repeat-hub and distinct-branch rules. Length can favor a
   chimera. This ordering affects representatives and group totals only.

### Rejected settings

An initial pass allowed unequal-length eukaryotic variants, accepted
continuation without confirming the preceding segment and used the whole
T to 2T range. Naegleria fell to 33,589 records and 6,656 partials but lost
10 of 3,800 matches. Salpingoeca lost six of 1,582. Many missing matches
had different boundaries from their proposed witnesses. With ORF-first
ranking, B. subtilis full recovery was unchanged but representative recovery
fell from 3,002 to 2,974 CDS. Retaining the old list of graph hubs in a
diagnostic regrouping still gave 2,974. Ranking longer walks first gave
3,152 in that replay. The final results use newly assembled and
independently realigned representatives.

A second pass kept nonidentical eukaryotic walks of different lengths
and required the extra flanking links. With the whole T to 2T range,
Salpingoeca still lost one of eight matches to targets shorter than 500 nt.
The final rule limits the extra reach to one read length and requires
singleton evidence for larger clusters of differences.

The first four runs informed development. Emiliania, Synechocystis and
Streptomyces provided additional checks on the second pass. Results for
all seven libraries, including all four bacteria, were available before
the final change. Dictyostelium was held out until the rules were fixed
because it has a matched reference label and a large fraction of partials
in the archived results.

## Measurement

Each of the eight panel libraries contains 5,000,000 read pairs, including
a nested sample of 1,000,000 pairs drawn with seed 20261221. The read-only
helpers verified the pinned 66-receipt snapshot, frozen code package and
archived QC and Mintx command metadata.
The archived assembler identity authenticates the inputs only. The local
sampler verified raw mate hashes and both nested samples, and both builds
used the same uncompressed 5M FASTQ files. The manifest records the accession,
QC receipt, eligible IDs digest, reference hashes and ordered mate hashes.
Salpingoeca, Emiliania and Streptomyces have exploratory reference labels.

Both binaries used `assemble --threads 4 --high-depth auto --fragment-storage auto`
with the panel organism, the paired mates, scratch directory, primary FASTA,
report, component confidence, representative FASTA and map. Bacteria used
`--genetic-code 11`, the four eukaryotes used code 1. Each representative
map and exact ordered FASTA subset passed `phase1_representatives.subset`.
Each full and representative FASTA was scored independently. The assembler
never sees eligible IDs, reference sequences, alignments or marker calls.

- Frozen `phase1_worker.euk_metrics` uses the archived eligible IDs and
  minimap2 2.31-r1302 RNA and genome alignments. bi90 requires at least
  95% identity, 100 aligned bases and 90% coverage on both sides. F1 in
  percent is 200 times maximum one-to-one matches divided by records plus
  eligible targets. Partial counts queries meeting query coverage but
  lacking a bilateral hit, excluding unmatched bilateral ties.
- Frozen `prokaryotic_recovery.score` via `phase1_panel.score_cds` uses
  the archived expressed CDS IDs, BED, circular origins and
  `minimap2 -x asm5 -c --eqx -t 4`. One contiguous alignment must cover
  at least 90% of a CDS at 95% identity within it. The digest is over
  sorted recovered IDs. Bacterial partial and eukaryotic CDS fields are
  inapplicable and left blank.
- `short` counts outputs below 300 nt. `short_hits` uses a separate bi90
  matching against eligible RNA targets below 500 nt or the Phase 1 CDS
  count below 300 nt. `chimera` counts candidates under the frozen rules.
- C and D are counts of complete and duplicated complete markers. D is a
  subset of C. Use the native v2 estimate, 125 eukaryotic or 116 bacterial
  markers per sample, with the same 0.7.0 scorer for both assemblies.
  These are neither official BUSCO results nor genomic copy-number estimates.
  The unmodified binary rejected the bacterial archive with
  `inconsistent OrthoDB_version`. The scorer was built with only the
  separate 12.1 importer change. Its index matched the published Phase 1
  SHA-256. Both archives were supplied offline and calls were recounted.

### Timing protocol

The host was an Apple M2 Max with 64 GiB RAM running macOS 27.3.1 on
arm64, with Rust and Cargo 1.100.1 and Python 3.14.7. Local scratch
occupied about 41 GiB with the development runs. The TSV reports
wall time from spawning the assembler until it exited, and that process's
peak resident bytes from `wait4`. Both include writing the two catalogs,
confidence table, group map and report. The full row carries the cost of
the entire invocation. Input checks, subset checks and scoring are outside
that interval. Auto storage chose disk in all eight libraries.

The first runs (`seconds`, `rss_bytes`) were in separate batches during
development. Transfers, sampling, tests and scoring overlapped parts of
those batches. In Naegleria even the unchanged graph build went from
7.20 to 30.26 seconds. For comparison use the `repeat_` columns. After
both initial runs, the two builds ran back to back once per library
without concurrent benchmark work. The updated build went first on
alternating libraries, starting with Naegleria. Each run verified the
input digests just before timing. The host was warm and shared, with no
cache reset. The JSON gives individual stage times in milliseconds.

### Output consistency

A separate Naegleria run used the updated build, the same inputs and a
fresh output directory. It substituted `--threads 1 --fragment-storage memory`,
omitted `--scratch-dir` and added `--gfa graph.gfa --filtered removed.fa`.
Both FASTAs, the representative map and the confidence table matched the
four-thread disk run byte for byte. The consistency check read 824,506 GFA
segments and reconstructed all 34,043 paths in FASTA order, reverse
complementing negative handles and checking each overlap before appending
the remaining bases. Every ID and sequence matched. The 147,014 filtered
records (18,430,728 bases) had consecutive IDs within each reason and
matched all eight pairs of report counters.

The CLI regression also checks primary and group abundance on a controlled
two-arm example with both storage modes, with and without the audit stream.
It verifies that the minor arm survives with stronger support and that the
two organism models differ at high depth. Quantification on real libraries
and downstream remapping rates were outside this comparison.

## Reproduction

### Reconstruct the measured source

Start at the repository root with `HEAD` at the revision containing this
report. Run the blocks in order in one Bash session on macOS arm64. Use
the toolchain listed above, with `python3.14` on `PATH`, the locked Cargo
dependencies cached locally and a temporary directory outside the repository.
The Git archive and commit-specific diffs exclude ignored data, working
tree edits and unrelated changes in the merged source.

```bash
set -euo pipefail
umask 077
work=$(mktemp -d "${TMPDIR:-/tmp}/mintx-redundancy.XXXXXXXX")
mkdir "$work/base"
git archive 3e7c5f80d2973567cbbc503eec5ee535e6487dc7 Cargo.toml Cargo.lock src crates tests |
  tar -xf - -C "$work/base"

cp -R "$work/base" "$work/scoring"
git diff be24387b3a376395ab13bbee1c361b50bf9d955b^ be24387b3a376395ab13bbee1c361b50bf9d955b -- crates tests |
  (cd "$work/scoring" && git apply -)

cp -R "$work/scoring" "$work/candidate"
git diff 004d45bc62cdc9b346974675c32301387d4296fd^ 004d45bc62cdc9b346974675c32301387d4296fd -- src crates tests |
  (cd "$work/candidate" && git apply -)
git archive HEAD bench docs | tar -xf - -C "$work/candidate"
cd "$work/candidate"
```

The common scorer adds only the OrthoDB 12.1 importer fix. The candidate
adds the redundancy changes to that tree. Running the driver from
`candidate` makes `phase1_plan.source_files()` read the reconstructed
Cargo files, `src`, `crates` and `tests`. The source digest excludes
`tests/`. Check both digests against the recorded values before building.

```bash
python3.14 -BS - <<'PY'
import json
from pathlib import Path
from bench import phase1_plan as plan

expected = json.loads(Path("docs/evidence/v3_redundancy.json").read_text())["source_sha256"]
files = plan.source_files()
base = Path("../base")
baseline = {p: plan.sha(base / p) for p in files if (base / p).is_file()}
plan.require(plan.source_hash(baseline) == expected["baseline"], "baseline source mismatch")
plan.require(plan.source_hash(files) == expected["updated"], "updated source mismatch")
PY
```

### Build and test offline

Build each tree in a separate Cargo target directory so no build reuses
another tree's artifacts. The [driver](../bench/v3_redundancy.py) looks
for three executables in `$work`. The updated assembler is `$work/updated`.

```bash
build_mintx() (
  cd "$work/$1"
  export CARGO_TARGET_DIR="$work/target-$1"
  cargo build --release --locked --offline -j 4
  cp "$CARGO_TARGET_DIR/release/mintx" "$work/$2"
  "$work/$2" --version
)
build_mintx base baseline
build_mintx scoring scorer
build_mintx candidate updated

cargo fmt --all -- --check
CARGO_TARGET_DIR="$work/target-candidate" cargo test --locked --offline --workspace --all-targets
python3.14 -BS -m unittest discover -s bench -p test_v3_redundancy.py
```

Formatting passed on the measured source. Its locked offline workspace run
passed **502 tests in 13 suites**, with none ignored or filtered out.
Both offline benchmark tests passed against the tracked evidence. The
later merged checkout passed **519 workspace tests**.

### Reproduce the eight-species panel

The [Phase 1 commands](phase1_completeness.md) give the archive pins.
Download and verify the two marker archives and minimap2 source in
scratch. The `prepare` stage requires read-only access to the Phase 1
inputs. All builds and assemblies run locally without a scheduler or
writes to the remote archive.

```bash
(
  cd "$work"
  for file in eukaryota_odb12.2.2026-05-13.tar.gz bacteria_odb12.2026-05-22.tar.gz
  do
    curl -q --limit-rate 19M -fsS "https://busco-data.s3.amazonaws.com/lineages/$file" -o "$file"
  done
  curl -q --limit-rate 19M -fsSL https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.31 -o mm.tar.gz
  test "$(md5 -q eukaryota_odb12.2.2026-05-13.tar.gz)" = 3df24ef73dfb0ce8487a889a163a4cff
  test "$(md5 -q bacteria_odb12.2026-05-22.tar.gz)" = a00b520c960409e7ffa01252e09cb733
  shasum -a 256 -c - <<'HASHES'
6267f7b111fe7826e0d9f2a3dcd2e01d5b3bb0c6e54476e3d1b08dcba96424ce  eukaryota_odb12.2.2026-05-13.tar.gz
8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6  bacteria_odb12.2026-05-22.tar.gz
bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b  mm.tar.gz
HASHES
  tar -xzf mm.tar.gz
  make -C minimap2-2.31 -j2 aarch64=1
)
for action in prepare assemble repeat score report
do
  python3.14 -BS bench/v3_redundancy.py "$action" "$work"
done
```

The driver writes `$work/v3_redundancy.tsv` and `$work/v3_redundancy.json`.
The `repeat` stage includes both reverse-order rechecks. The reported
validation compared all 32 score rows with the recorded FASTA and native
output hashes and all 36 timed assembly output sets with the measurement
hashes.

The original measurements used the same read-only preparation helpers in
batches. Transfers ran sequentially at up to 19 MiB/s. Sampling could
begin on verified local files while later transfers were in progress.
Baseline scoring for seven libraries preceded the final algorithm choice.
Dictyostelium was prepared, assembled, repeated and scored after those
libraries.
