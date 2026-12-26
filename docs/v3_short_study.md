# Residual terminal tags in short-read eukaryotic assembly

**Keep terminal clipping opt-in and the depth rescue bench-only.** With
separate bi90 matchings, clipping left full short recovery at **105/1,049**
and raised low-expression recovery from **200 to 201/20,978**. Only
SRR5285482, the library that motivated clipping, changed. Appending short
depth rejects to the clipped arm recovered **four more short IDs** across
three libraries, at a cost of **2,911 extra outputs**. F1 fell in all four.

## Separate one-to-one recovery

Each column uses all queries and restricts eligible **references** before
matching. Short means <500 nt, low means 1 ≤ Salmon TPM <5. Values show
control → feature / eligible IDs, with a single count when unchanged.
The intersection has the same result for both catalogs.

|Run|Full short|Full low|Representative short|Representative low|Short and low|
|---|---:|---:|---:|---:|---:|
|SRR5285482|11 / 317|12 → 13 / 6,768|8 / 317|9 → 10 / 6,768|0 / 48|
|SRR11214545|11 / 293|46 / 5,858|11 / 293|43 / 5,858|0 / 45|
|SRR15294172|6 / 250|20 / 5,690|5 / 250|20 / 5,690|0 / 58|
|SRR27930027|77 / 189|122 / 2,662|70 / 189|101 / 2,662|No targets|
|Pooled|105 / 1,049|200 → 201 / 20,978|94 / 1,049|173 → 174 / 20,978|0 / 151|

Full short recall was 10.010% in each arm. Low recall rose from 0.9534%
to 0.9581%. The [separate scores and tie bounds](evidence/v3_short_study_separate.tsv)
show why the assignment convention matters. Among equally large global
solutions, full short counts can range from 102 to 105 in either arm.
Low counts can range from 76 to 200 in control and 75 to 201 with the
feature. Thus the extra low hit raises the attainable maximum even as
the minimum falls. The representative ranges are 91–94 short in both
arms and 27–173 → 28–174 low.

## Global assignment and side effects

[Per-library measurements](evidence/v3_short_study.tsv) and
[reference strata](evidence/v3_short_study_strata.tsv). Each cell gives
control → feature matches / eligible IDs after assigning one global
maximum per full catalog, with one value when unchanged.

|Run|All|<500 nt|Low|Short and low|
|---|---:|---:|---:|---:|
|SRR5285482|895 → 949 / 20,555|11 / 317|10 → 11 / 6,768|0 / 48|
|SRR11214545|1,276 / 22,619|10 / 293|41 / 5,858|0 / 45|
|SRR15294172|1,141 / 21,853|6 / 250|15 / 5,690|0 / 58|
|SRR27930027|2,672 / 11,309|76 / 189|90 / 2,662|No targets|
|Pooled|5,984 → 6,038 / 76,336|103 / 1,049|156 → 157 / 20,978|0 / 151|

Under this tie rule short recall stayed at 9.819%. Low recall rose from 0.7436% to
0.7484%. The low gain `AT4G34265.6` (766 nt, TPM 3.928484) acquired its
first qualifying alignment. The control's 668/720 identical aligned bases
missed the identity cutoff. A candidate alignment had 720/733. The short
gain `AT2G40205.1` covered 348/349 target bases. The short loss
`AT3G52105.1` retained the same 463 aligned bases but its query grew
from 500 to 515 nt, dropping below 90% query coverage. These three IDs
were required by every maximum matching in the arm that recovered them.
As a diagnostic, removing each such ID from that arm's graph reduced
the global maximum by one. The rule can redirect graph paths even when
the original output lacks the tag.

### Tradeoffs

Counts sum across libraries. Pooled percentages use summed denominators.
Mean F1 weights each library equally. Representatives use the assembler's
ordinary selection on each arm and are realigned independently.

|Metric|Full control → feature|Representatives control → feature|
|---|---:|---:|
|bi90|5,984 → 6,038|5,211 → 5,290|
|Assigned ID gains / losses|66 / 12|89 / 10|
|First / last bilateral hit|68 / 9|93 / 9|
|bi95|2,698 → 2,734|2,299 → 2,350|
|Pooled precision %|7.7530 → 7.9924|8.1225 → 8.2344|
|Pooled recall %|7.8390 → 7.9098|6.8264 → 6.9299|
|Pooled F1 %|7.7958 → 7.9509|7.4183 → 7.5260|
|Mean F1 %|8.7856 → 8.9257|8.5599 → 8.6788|
|Records|77,183 → 75,547|64,155 → 64,243|
|Outputs <500 nt|28,878 → 28,671|26,771 → 26,793|
|Outputs <300 nt|9,964 → 9,904|9,482 → 9,470|
|Partials|59,050 → 57,892|51,408 → 51,427|
|Split flags|536 → 536|339 → 352|
|Split flags at MAPQ ≥5|286 → 279|182 → 187|

Three of 12 full assignment losses still had qualifying hits. In
representatives short matches stayed at 92 (two gained, two lost), low
matches rose from 123 to 124, and no reference in the intersection
matched. The representative catalog added 22 short outputs and 13 split
flags. In SRR5285482, full outputs carrying the suspect word at an end
fell from 5,500 to 313 and graph segments from 362,105 to 333,024.
The increased full F1 partly reflects fewer outputs. The expression
threshold, annotation boundaries and transcript similarities limit the
interpretation of small ID changes. Shared biological leaders could also
pass these heuristics. A useful next check is independent paired libraries
with known template-switching protocols and verified RNA ends.

## Bench-only depth rescue

Take the feature's full FASTA and append each `filtered_depth_` walk
of 300–499 nt in file order. The lower limit uses the existing 300 nt
output bin to exclude the shortest fragments. The filtered FASTA has
no numeric support counts. Keep just the first copy of an exact sequence
or its reverse complement, including comparison with existing outputs.
Allocate fresh `rescue_N` query IDs, skipping occupied names. The selector
reads only the two assembler FASTAs. This was one fixed rule with no
threshold sweep. It does not use TPM, alignments or reference sequences.
Realign the entire augmented catalog and require the original PAF to
remain its exact prefix. No representative reselection or Rust change
is involved.

[Full-catalog rescue measurements](evidence/v3_short_study_rescue.tsv)
compare the feature alone → feature plus rescue. Separate low and
intersection counts were unchanged in each run.

|Run|Separate short|All bi90|Added records|Added partials|Added split flags|F1 %|
|---|---:|---:|---:|---:|---:|---:|
|SRR5285482|11 → 12|949 → 950|487|434|0|5.5898 → 5.5165|
|SRR11214545|11 → 12|1,276 → 1,277|1,066|868|1|5.3808 → 5.2666|
|SRR15294172|6 → 6|1,141 → 1,141|605|547|0|5.3086 → 5.2349|
|SRR27930027|77 → 79|2,672 → 2,674|753|474|0|19.4235 → 18.9203|
|Pooled|105 → 109|6,038 → 6,042|2,911|2,323|1|7.9509 → 7.8065|

The four new bilateral targets were `AT4G00530.1`, `ATCG00730.1`,
`FBtr0081920` and `FBtr0087494`. The second carries a `Pt` reference
label and is included by the fixed eligibility manifest. Each new
query with a bi90 hit had exactly one such target, previously unhit.
All four gains survive ties. The full short range moved from 102–105 to
106–109, with 103 → 107 under the global tie rule. Separate short recall
rose from 10.010% to 10.391%. Low stayed at 201/20,978 and the intersection
at 0/151. The five opportunities in the diagnosis below were found in
the **control** across all rejected lengths. The rescue uses the feature's
rejects and a narrower length window. The same panel motivated the
experiment, so the four gains cannot establish sensitivity in new libraries.

This cost about 728 extra records per additional short ID. Records rose
from 75,547 to 78,458, all the increase below 500 nt (28,671 → 31,582,
up 10.15%). Partials rose from 57,892 to 60,215, accounting for 79.8% of
the additions. Split flags rose from 536 to 537, with 279 at MAPQ ≥5
in both arms. Pooled precision dropped from 7.9924% to 7.7009%, recall
rose from 7.9098% to 7.9150%, and bi95 rose from 2,734 to 2,735.
The added Python process took 1.025 s wall and 0.821 s CPU summed over
the panel, with peak RSS 37.9 MiB. These are single, noisy observations
including startup, FASTA scanning and copying, excluding assembly,
alignment and scoring. Both primary arms already wrote filtered FASTA.

## Where recovery stalls

The [earlier low-expression study](v3_low_expression_coverage.md) found
frequent gaps in read support. [Retrying unused bridges](v3_low_bridge_retry.md)
usually reproduced rejected walks. [Shortening k](v3_low_expression_short_k.md)
lost as many low-expression hits as it gained. The present study keeps k,
graph simplification, seed order, walking, termination and rejection rules fixed.

The [diagnosis](evidence/v3_short_study_diagnosis.tsv) starts from the
unmodified snapshot. The walker seeds long uncovered segments first, skips
spans below STEP and very shallow short seeds, and marks traversed segments
covered before the final checks. A segment can therefore be covered but
never emitted. To estimate opportunities we aligned compact GFA segments
of at least 90 nt and the entire filtered FASTA separately to the same cDNA.
Neither enters the scored catalog.

Among expressed references with **no** qualifying bilateral hit, only
five short references and zero low-expression references had one in the
filtered walks. All five failed depth. Only two short and two low-expression
references had such a hit to a single graph segment. The unused column
counts those with no such segment in a surviving GFA path. This count
was zero in both strata across all libraries. The screen
cannot distinguish missing seed evidence from simplification, multi-segment
paths or alignment misses. The diagnostics overlap.

More often a query covered ≥90% of the missed reference but had too much
unaligned sequence (89 short, 10 low). Conversely, 50 short and 228 low
had an alignment covering ≥90% of a query and 80–<90% of the reference.
Shortening cannot fill those gaps. The [termination rule](v3_termination.md)
retains at least 600 nt and addresses a different problem.

## Experiment

In SRR5285482 many unrelated 5′ overhangs shared `CAACGCAGAGTACGGG`.
In the first 4,096 raw pairs this 16-mer started at offsets 0–8 in 140
left and 152 right reads (292 pairs), with 117 and 132 distinct unambiguous
12-base contexts immediately afterward. Only two reads contained it further
inside. It was absent from the equivalent prefix samples of the other
libraries. This pattern is consistent with residual template-switching
sequence. The precise protocol and true RNA ends are unknown.

The [Rust experiment](../crates/mintx-v3/src/short_study.rs) infers its
own word without access to alignments, gene labels, TPM, run IDs or the
word above. It is compiled into the assembler only with the Cargo feature
`mintx-v3/short-study`. The feature also runs in an all-features build.
There is no CLI or public API change.

* For the eukaryotic model with the ordinary short-fragment policy, require
  4,096 sampled paired fragments. Search both mates at offsets 0–8 for a
  16-mer containing all four bases, no ambiguity and ending in exactly
  three Gs. Count each word once per pair. Require ≥64 pairs and at
  least twice the count of every other word.
* Require ≥16 distinct following 12-mers on **each** mate and at most one
  internal read occurrence (offset >8, once per read) per eight supporting
  pairs. This reduces the chance of learning an abundant biological repeat.
* After mate merging, before correction counts and graph seeding, remove
  through an exact word in the same prefix window and symmetrically clip
  the reverse complement at the other end. Keep the original sequence if
  fewer than 31 bases would remain. The fragment boundary and input
  records are preserved. Partial tags and sequencing errors can escape.
  The study tracks the observed word separately in each FASTA (`tag_ends`,
  records with either orientation at its respective end).

## Scoring

The four [public runs](evidence/recovery_inputs.tsv) are three complete
Arabidopsis libraries and the first million Drosophila pairs. All 5,143,493
pairs and all expressed targets enter evaluation. Each stage checks
SHA-256 for both mates, uncompressed cDNA, Salmon and the sorted JSON ID
array, plus the eligible count. The fly mate hashes cover gzip bytes.
The manifest's historical assembly and genome columns are outside this
RNA-only comparison. The current control is assembled from source.

Minimap2 2.31-r1302 aligns full and ordered representative catalogs
independently with `-t 2 -x asm5 -c --secondary=yes -N 20`. Use all Salmon
TPM ≥1 targets, both strands, block ≥100 and identity ≥95%. bi90 requires
≥90% coverage of **both** sequences in a single alignment, bi95 requires
≥95%. Precision, recall and F1 in percent use 100 M/Q, 100 M/T and
200 M/(Q+T) with M one-to-one matches, Q all records and T all eligible
IDs. Partials meet the query test without any eligible bilateral hit.
Unassigned bilateral ties stay out of partials.

For each library, arm and catalog, build the same bilateral graph once.
Following [redundancy](v3_redundancy.md) and
[low-expression paths](../bench/low_expression_paths.py), rerun the
[maximum one-to-one matching](../bench/one_to_one_recovery.py) on each
reference subset separately. Retain every query, even one ≥500 nt matching
a short reference. Each matching can use a query only once. A query may
count in several separate analyses, so the counts cannot be added.

The `separate` maximum is also the largest number of cohort IDs that can
participate in a global maximum. The `minimum` is global bi90 minus the
maximum against the cohort's complement. A maximum on either subset can
be extended by augmenting paths without dropping any already matched
reference. The `assigned` column counts cohort IDs in one global solution.
Apply the [existing tie rule](../bench/low_expression_stages.py) on
disconnected components, dropping dispensable reference IDs in lexical
order while retaining maximum cardinality. Check the global bi90 and
bi95 counts against the original scorer. Assignment gains and losses
compare ID sets within a library. Edge counts credit every target with
a bilateral hit. Ties and aligner limits can change which similar
isoform receives credit.

The [split proxy](../bench/low_bridge_retry.py) flags a query with two
≥95%-identity cDNA alignments of block ≥100, on different genes or opposite
strands, each spanning at least one quarter of the query (floor, clamped
to 100–200 nt), overlapping by at most one quarter of the shorter span.
`split5` additionally requires both MAPQs ≥5. These are screening flags.
The [Phase 1](phase1_completeness.md) genome measure, marker completeness
and remapping are outside this comparison.

## Cost and equivalence

The [timings](evidence/v3_short_study_timings.tsv) include both catalogs,
GFA, audit and reports, excluding scoring. Wall time runs from spawn to
exit. CPU sums user and system seconds, and RSS is peak resident bytes
from macOS `wait4` for the assembler process. Below, values are disabled
→ feature. Times average the two warm runs (trials 1 and 2), then sum
across libraries. RSS takes the maximum.

|Run|Wall s|CPU s|RSS MiB|
|---|---:|---:|---:|
|SRR5285482|39.36 → 41.83|12.93 → 12.57|494.0 → 488.3|
|SRR11214545|22.26 → 28.41|14.23 → 14.40|566.2 → 569.8|
|SRR15294172|11.08 → 11.44|13.11 → 13.13|557.4 → 556.8|
|SRR27930027|15.94 → 18.38|15.54 → 14.60|462.8 → 462.1|
|Panel|88.64 → 100.05|55.81 → 54.70|566.2 → 569.8|

Wall time rose 12.9%, CPU fell 2.0% and peak RSS rose 0.6%. Concurrent
work on this shared Mac varied during the trials. In the one changed
library the wall delta reversed from +15.44 to −10.51 s. Even the
unchanged SRR11214545 control took 30.06 and 14.47 s. No cache flush
or isolation was attempted. The timings cannot resolve the overhead.

All 12 disabled assemblies reproduced the pristine outputs. Each arm
repeated its own outputs in all four libraries. The timing digest covers
SHA-256 of full and representative FASTAs, GFA, representative map,
component confidence and filtered FASTA together with the report fields
other than milliseconds. The three unchanged libraries also matched across
arms. These comparisons cover paired eukaryotic short reads with automatic
correction, k and storage settings. Correction was on, fragment storage
was in memory, and k was 25, 25, 23 and 31 in table order.
Quantification and long-read support were off. No prokaryote or single-end
efficacy claim follows.

## Reproduction

The recorded runs used Mintx 0.7.0 at the pre-rewrite revision
`8caa3acb645383693e9000ba5ee1f82608b8a643` on macOS 27.3.1 arm64 with
Rust and Cargo 1.100.1 and Python 3.14.7. That ID is historical only.
The public archive below has identical Rust inputs and supplies the
evaluators with sanitized paths, aliases and commit pins. The tables
describe the original runs. Later builds have additional changes.

### Prepare both source trees

Start at the root of the public checkout containing this study. If a shallow
clone lacks the revision, run `git fetch --unshallow origin` before going
offline. Use one Bash session with the tools on `PATH` and cached locked
crates. If `python3` selects a different interpreter, set `PYTHON` to the
absolute path of Python 3.14.7.

Keep the pristine export for the diagnostic control. Overlay only
the four feature files, study driver, tests and six recorded tables in the
second export. In particular, `followup` reads the original scores and
timing fingerprints from that export.

```bash
set -euo pipefail
umask 077
py=${PYTHON:-$(command -v python3)}
replay=$(mktemp -d)
mkdir "$replay/pristine" "$replay/source"
git archive --format=tar -o "$replay/base.tar" 02bded409c88d8f3ef0ac430b7b2621d8487b31f
tar -xf "$replay/base.tar" -C "$replay/pristine"
tar -xf "$replay/base.tar" -C "$replay/source"
COPYFILE_DISABLE=1 tar -cf "$replay/study.tar" crates/mintx-v3/Cargo.toml \
  crates/mintx-v3/src/{input,overlap,short_study}.rs \
  bench/v3_short_study.py bench/test_v3_short_study.py \
  docs/evidence/v3_short_study{,_diagnosis,_rescue,_separate,_strata,_timings}.tsv
tar -xf "$replay/study.tar" -C "$replay/source"

check_source() {
  PYTHONPATH=bench "$py" -BS - "$1" <<'PY'
import sys
import phase1_plan as plan
actual = plan.source_hash(plan.source_files())
plan.require(actual == sys.argv[1], f"Unexpected source digest {actual}")
PY
}
cd "$replay/pristine"
check_source bee01994ae69c4c38812755e21c210615943ef9616911968d3d6713a71ca5fb3
cd "$replay/source"
check_source 4e906256888d7992001ae02bbcfe9002b8543de4452818a9bbda37e859fe719d
shasum -a 256 -c - <<'SHA'
74f23399534eddaae0aa850ab7607972422e50fa852e1708cbfc25b7d1027c0c  bench/v3_short_study.py
15d67789c37c9bbca0e788ff31665cae95b884b940d9d5593856b69e4c6f8a51  docs/evidence/recovery_inputs.tsv
SHA
"$py" -BS -m unittest discover -v -s bench -p test_v3_short_study.py
```

### Build both arms

Set `MINTX_INPUTS` to the absolute path of the read-only input root
[described below](#input-layout). Both workflows use the same two builds
and separate work directories. The driver requires minimap2 2.31-r1302.
The executable on the measurement host had SHA-256
`9e353c8cf544cf0b89b0b3a01c5a14e30149b3d7ee56c46a4d9e4827fcf4f02d`.

```bash
inputs=${MINTX_INPUTS:?}
export TMPDIR="$replay" CARGO_TARGET_DIR="$replay/target" CARGO_NET_OFFLINE=true
export CARGO_BUILD_JOBS=2 RUST_TEST_THREADS=2
cargo build --locked --offline --release --features mintx-v3/short-study
cp "$CARGO_TARGET_DIR/release/mintx" "$replay/candidate"
cargo build --locked --offline --release
cp "$CARGO_TARGET_DIR/release/mintx" "$replay/disabled"
cargo fmt --all -- --check
cargo test --locked --workspace --all-targets
cargo test --locked --workspace --all-targets --features mintx-v3/short-study
export MINTX_TEST_MINIMAP2="$inputs/next-20261222/minimap2-2.31/minimap2"
PYTHONPATH=bench "$py" -BS -m unittest bench/test_v3*.py bench/test_low_*.py \
    bench/test_one_to_one_recovery.py bench/test_selection_recovery.py \
    bench/test_transcript_output.py bench/test_evaluate_real_rnaseq_assemblies.py \
    bench/test_orf_default_comparison.py
```

### Separate matchings and depth rescue

```bash
work="$replay/followup"
mkdir "$work"
cp "$replay/candidate" "$replay/disabled" "$work/"
"$py" -BS bench/v3_short_study.py replay "$work" "$inputs"
"$py" -BS bench/v3_short_study.py followup "$work" "$inputs"
cmp "$work/v3_short_study_separate.tsv" docs/evidence/v3_short_study_separate.tsv
```

The original replay ran one assembly per arm per library, serially. The follow-up
verified eight assembly fingerprints including filtered FASTAs, 16 FASTA
hashes, 16 PAF hashes and the primary scores. It wrote
`v3_short_study_separate.tsv` and `v3_short_study_rescue.tsv` to `$work`.
The only timing columns in these tables cover the added rescue step.
For an independent check we ran `low_expression_paths.summarize(paf,
eligible, cohort)` for each of the 60 rows. Its `low_one`, `low_min`
and `one90` agreed with the separate maximum, minimum and global bi90.
Formatting passed. Each locked workspace run passed 596 tests in 13 suites.
The Python command passed 150 tests, including live strand alignment.
No tests were skipped.

### Original diagnostic and timing study

For the original four TSVs, build the control in the pristine archive
with its own target directory. Run the same [driver](../bench/v3_short_study.py)
from the study export for all three stages. This keeps the control free
of feature code and the timing runs separate from the follow-up.

```bash
work="$replay/timing"
mkdir "$work"
(
  cd "$replay/pristine"
  export CARGO_TARGET_DIR="$replay/control-target"
  cargo build --locked --offline --release
  cp "$CARGO_TARGET_DIR/release/mintx" "$work/control"
)
"$py" -BS bench/v3_short_study.py probe "$work" "$inputs"
cp "$replay/candidate" "$replay/disabled" "$work/"
"$py" -BS bench/v3_short_study.py measure "$work" "$inputs"
"$py" -BS bench/v3_short_study.py report "$work" "$inputs"
for table in v3_short_study{,_strata,_diagnosis}.tsv; do
  cmp "$work/$table" "docs/evidence/$table"
done
```

The four TSVs go to `$work`. `probe` uses the pristine binary.
`measure` runs serially, one warm-up per build and two timed pairs in
opposite orders, alternating the first arm across libraries. `report`
checks output hashes, scores each catalog and compares the disabled full
PAF with the pristine alignment. A separate pilot in SRR5285482 preceded
the timed panel. Only panel trials enter the timing table. Compare the
timing and rescue tables on all fields except elapsed time, CPU time,
peak RSS and inference time, which can vary between runs.

### Input layout

The driver resolves the plant mates and cDNA from
`graph-ablation-20261225/inputs/<run>/{r1.fq,r2.fq,templates.fa}` and Salmon
from `shirokane-v3-busco-20261220/input/<run>/quant.sf`. The fly inputs under
`dec19-isoforms` are `fly150/reads_{1,2}.fq.gz`, `fly150/salmon/quant.sf`
and `flyref/Drosophila_melanogaster.BDGP6.54.cdna.all.fa`. Minimap2 is at
`next-20261222/minimap2-2.31/minimap2`. The assembly invocation is

```bash
"$binary" assemble --threads 2 --organism eukaryote -1 "$r1" -2 "$r2" \
    -o "$dir/full.fa" --scratch-dir "$dir" --filtered "$dir/filtered.fa" \
    --report "$dir/report.tsv" --component-confidence "$dir/confidence.tsv" \
    --representatives "$dir/rep.fa" --representative-map "$dir/map.tsv" --gfa "$dir/graph.gfa"
```
