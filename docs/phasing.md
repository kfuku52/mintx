# Experimental local SNP phasing

`--phased-out FASTA` writes a **standalone alternative** to the full short-read
catalog. It tests local combinations of SNPs against raw fragments and can
replace individual bases in an apparent mosaic. Every primary record occurs
once, in the same order, orientation and length, including unchanged records.
For example, `tx7` becomes `>tx7.phased len=412` for a 412-base transcript.
An empty primary produces an empty alternative.

The primary FASTA, GFA segments and paths, representative and filtered sets,
quantification, reports and sample products retain their original meaning.
The existing graph step counted by `phased_paths` still runs independently.
The derived sequences have no new graph paths or abundance estimates. No
joins, splits, deletions, indels, extensions or extra isoforms are attempted.
Omitting the option adds no phasing pass or index. The [raw profile](profile.md)
is independently optional. See the [biological comparisons, simulations
and costs](diversity_validation.md) from the development build.
To use local phase evidence to choose an existing primary sequence per
group, see the [representative selection experiment](diversity_representatives.md).

## Use

```sh
mintx assemble -i leaf.fq.gz -o se.fa --phased-out se.alt.fa
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o pe.fa --gfa pe.gfa \
  --profile-out raw.json --phased-out pe.alt.fa.gz
mintx sample --manifest leaf.json --organism eukaryote --genetic-code 1 \
  -t 2 -o leaf --phased-out leaf.alt.fa
```

* Use re-readable short-read files. `assemble` accepts SE or inward-facing PE
  FASTA/FASTQ including compressed files, two files or `-i pairs.fq --interleaved`,
  and resolved SRA/SRA Lite with the usual VDB dependency. `sample` keeps its
  [offline manifest rules](sample.md#input-requirements). Short-read stdin,
  pipes, BAM collation, long-only and hybrid requests are rejected. Layout and
  mate-ID checks apply. Incompatible individual pair geometries give no vote.
* Choose a distinct file, never `-`. Its own `.gz` suffix controls compression.
  Input aliases, caches, implicit and explicit outputs including the JSON
  are checked for collisions. `assemble` allows replacement at an explicit
  output and honors `--no-default-outputs`.
* For `sample`, choose a new file outside the sample under an existing parent.
  Repeat the same command with `--resume` to verify it, or add or omit either
  external option on resume. The files are independent of the sealed plan.
  The workflow validates the sample, recomputes requested data and compares
  **all** existing external files byte for byte after decompression before
  creating any missing ones. A different file or symlink fails.
  Across builds, use a [new external JSON path](profile.md#inputs-outputs-and-resume)
  if the old profile lacks `evidence.spectrum_fit`,
  `metrics.phred_expected_error_q20`, `evidence.conditional_dosage` or
  `evidence.nearby_variation`. Each addition changes the JSON bytes even on
  abstention. Conditional dosage and nearby variation leave phasing unchanged.
  Use a fresh external FASTA path too if the Q20 noise estimate changes a
  phased sequence. The saved sample and primary assembly are unaffected.
* Keep inputs immutable. Computation and budget checks finish before either
  optional file is published. Publication is atomic per file. A late failure
  returns an error and can leave finished primary products, a sealed sample
  or a previously published sidecar in place. A replay failure preserves
  the existing alternative.

## Evidence and choices

1. Replay raw fragments before correction, barcode removal, trimming or
   merging. This includes fragments later dropped in sample preparation.
   Use the effective `assemble` read or base limit including assembly overrides,
   independent of quantification. Use whole pairs and sorted sample runs.
   Stop at 2,000,000 fragments or 300,000,000 bases across runs, before a
   fragment that would overflow. Exact limits can set `capped` even at EOF.
   Oversize fragments (either end >1,024 bases) and sample adapter hits
   consume budget and give no placement. Mask bases below Q20. Uniform Q3
   and Q30 reads, FASTA and SRA Lite are unscored. Mask uniform Q3 reads
   completely and retain the sequence of uniform Q30 reads.
2. Measure the [profile prefix](profile.md#cost-and-sampling) of up to
   100,000 fragments and 30,000,000 bases. Reuse its raw statistics when
   already requested at this limit. Shortening the JSON sample or supplying
   labels has no effect on the alternative. Set the required number of
   independent starts `r` to three. Use two only when **all** of these hold.
   * At least 512 distinct, adapter-free strings and at least half the
     eligible fragments remain after conservatively subtracting both
     duplicate copies and adapter hits.
   * At least 512 callable contexts give expressed π ≥0.0005. At least
     12 biallelic contexts and ≥75% of them have multiple distinct fragment
     strings for each allele.
   * At least one error proxy has enough support. The maximum `e` over
     supported proxies must be ≤0.01.
     Include `phred_expected_error_q20` at ≥10,000 **retained scored bases**,
     `mate_error_proxy` (half the mate disagreement rate) at ≥1,000 comparable
     centers and `singleton_disagreement` at ≥1,000 depth-qualified observations.
     With none available, report `error_proxy=unknown` and keep three starts.

   The [retained Phred mean](profile.md#read-evidence) averages `10^(-Q/10)`
   over scores Q ≥20. Its mathematical maximum is 0.01, so it alone cannot veto the
   0.01 cut. It supplies a continuous noise floor for local support in step 4
   and an availability guard when empirical evidence is sparse. A supported
   mate or singleton proxy above 0.01 still vetoes two starts. The cut uses
   full precision before rounding the log. These proxies do not calibrate
   actual error rates. The JSON still reports `phred_expected_error` before
   masking. Changing only sub-Q20 scores leaves phasing unchanged when the
   mask and per-read score availability stay the same.
3. Place both orientations by exact closed syncmers (19 bases, subword 11).
   Exclude words repeated within any record or with >8 catalog hits. Require
   two anchors ≥4 starts apart at one offset per target. Drop ends with
   >512 anchor hits or >8 candidate offsets. Require the entire end or an
   overlap ≥40 bases and ≥half the end, ≤20% missing and ≤6% mismatching.
   PE requires both ends on one target, inward, with span ≤600 and no
   competing span. Shared collinear isoforms can receive the same fragment,
   once per target. Overlapping bases count once, disagreements never vote.
4. Screen unsaturated biallelic sites at depth `n ≥ 2r + 2` with at most one
   other vote. Both alleles need ≥5%, ≥`r` votes and ≥`ne + 3 sqrt(ne)` votes
   for available error proxy `e`. Require unique strand-resolvable 12+12
   flanks with ≥6 transitions and no repeated anchors. Retain weaker sites
   as barriers from two votes for the same alternate, except exactly two
   above depth 40 under the two-start policy.
5. Replay the same prefix if candidates exist. Check counts and a digest of
   sequences and qualities. Require `r` different outer starts **and** stops
   per allele on complete flanks. Compatible nearby candidate bases may
   vary. Only fragments observing both SNPs can support a link, including
   across a PE gap. Require three usable bases on both sides for positive
   support. Even a single competing combination vetoes a link. If each of
   three combinations occurs on at least two fragments, also protect both
   incident blocks, including for pairs spanning other SNPs or a mate gap.
   These repeated observations can only veto changes. More than 32 candidates
   in a fragment span blocks that region.
6. Follow adjacent sites with two complementary combinations, at least one
   independently replicated. Require both combinations replicated on a
   contradicted link to initiate repair and replicated support for every
   replacement edge. Prefer fewer substitutions. On ties try to retain
   uniquely represented catalog alleles, then keep the smallest canonical
   flank key unchanged. Try the other tied path if necessary. A weak or
   missing link freezes its endpoints. A blocked path may still have an
   interior that rejoins unchanged bases on both sides, with both patterns
   replicated at every repaired switch.
7. Reject incompatible longer projections, including third paths across a
   masked site. Require witnesses for changed consecutive marker runs as
   far as observed and for **every complete 26-mer** across each substitution
   on individual ends. At the first and last candidate, also veto an observed
   outer mismatch 26–153 bases away if the proposed allele has no matching
   observation there. A PE gap never certifies its intervening sequence.
8. Test all proposals together against both catalogs. Reject exact duplicates
   and containment on either strand. Preserve both original bases of shared
   polymorphic columns defined by the original flanks, vetoing changes at
   more complex shared columns. Revert whole records on conflict, propagating
   any loss of a protected allele.

These are experimental safeguards. They cannot recover phase beyond observed
links or guarantee consistent ancestry across a transcript. Low coverage,
unseen rare combinations, positional duplicates, shared exons, similar gene
copies and systematic errors can still cause missed or incorrect changes.

## How the 16 diagnostic groups apply

| Evidence | Use in the experiment |
|---|---|
| 1. Relative dosage and heterogeneous mixtures | Descriptive fits only. No inferred chromosome count, donor count or global haplotype cap |
| 2. Individual heterozygosity | Depends on supplied metadata and stays out of phasing |
| 3. Expressed diversity | Supported π can lower the start requirement. Unfiltered and depth-stratified π expose noise and sampling sensitivity |
| 4. SNP density and template replication | Use replicated biallelic contexts and duplicate counts. Density alone cannot distinguish errors |
| 5. Minor frequencies | Require a local support floor. The global histogram cannot assign a parent |
| 6. Linked haplotypes | Test actual local combinations. The profile's 31-base interiors summarize shorter-range complexity |
| 7. Error | Use supported Phred, mate and singleton proxies plus base masks |
| 8. Coverage and callability | Require prefix support to relax thresholds and local depth to call each site |
| 9. Expression range | Descriptive. Transcript abundance cannot establish linkage |
| 10. Allelic imbalance | Preserve skewed supported combinations. No preference for the most abundant path |
| 11. Repeats | Exclude repetitive anchors and ambiguous local flanks |
| 12. Paralog or homeolog sharing | Limit multiple placements, test competing projections and protect catalog alternatives |
| 13. Splice gaps | Reject competing insert spans. No splice inference or gapped realignment |
| 14. Terminal bias | Sparse 3′ or 5′ coverage can remove evidence. No end extrapolation |
| 15. Contamination | Omit adapter hits. Sample screen rates provide context only |
| 16. Strand | Orient by physical matches and mate geometry. ORF sense estimates and strand skew do not choose the sequence |

## Cost and reporting

`--max-memory` is a cooperative process RSS budget. Phasing rejects an
explicit limit below 64 MiB up front. Larger budgets can still fail during
indexing, replay, proposal checks or serialization. Decoder buffers and
lookahead for a whole fragment can exceed sampling limits. There is no
spill or partial catalog mode. Exceeding any of these bounds fails before
publication of the alternative.

| Object | Limit |
|---|---|
| Primary | 131,072 records, 24,000,000 bases total, 262,144 per record |
| Index and pileup | 8,388,608 anchors, four 16-bit counts per primary base |
| Candidate positions including barriers | 524,288 |
| Containment check | 2²⁶ probes and 2³⁰ bases of candidate comparisons |

Without an explicit memory budget, the pileup pass can place blocks of
512 eligible fragments on scoped workers. The reader applies their results
in input and target order. It counts toward `-t`, with at most seven workers
and no more threads than the available parallelism. Workers start only for
full blocks. A single thread does the mapping directly.

The pass retains a prefix of complete decisions, including failures to
place and all accepted targets. Each eligible fragment uses one count byte
plus eight bytes per accepted target for its ordinal, strand, signed origin
and insert span. The pass budgets 24 MiB for entries and block
metadata, plus vector capacity and the bounded working buffers. Each worker
and the reader hold at most one block of masked ends. No IDs, qualities or
oversize records enter the blocks. A failed cache reservation, overflow or
partial last block leaves the remaining fragments to be mapped again.
With `--max-memory` both passes use the original streaming strategy.

The link pass still reads and validates the input. Before using **any**
decision in a block it verifies the SHA-256 digest of the raw prefix through
that block, including the mate layout, lengths, sequences, qualities and
skipped fragments. It reconstructs both clipped overlaps from the current
masked bases, strand and original outer coordinates. The full replay counts
and final digest must still match. No decisions persist across invocations
or sample resumes.

The `mintx phase` stderr line reports sampled, excluded and placed fragments,
prefix diversity, noise, replication and start threshold, candidate and
eligible sites, eligible and contradicted links, links repaired after catalog
checks, vetoed records, total and changed records and substitutions. A
contradiction is a disagreement with observed combinations. It is not a
measurement of true parental switches.

## Reproducing the checks

Run `cargo test --locked --offline -p mintx --bin mintx --test cli_phase -j 4`.
The CLI test builds 36 source pairs with staggered SNPs, skewed expression
and substitution errors. It runs `simulate` and `assemble` on SE and PE reads,
checks changed windows against actual ends, scores both FASTAs at the same
source coordinates and compares the other products except elapsed times.
The separate controls exercise rare paths, mixtures, repeats, missing and
discordant evidence, strand reversal, paired gaps and resume.

### Development simulation

The motivating observation was an increase in discordant adjacent markers
beyond 25 bases in the supplied plant SE100 and PE101 summaries. No real
sample or marker file was used here. The following synthetic sensitivity
check used two independent truth/read seeds, 7531/158 and 31627/609.
In a fresh directory per seed, generate the inputs with Python 3.14.

```python
import random
r = random.Random(7531)  # or 31627
with open("truth.fa", "w") as fa, open("weights.tsv", "w") as weights:
    for i in range(2000):
        n = r.randrange(600, 2101)
        a = "".join(r.choices("ACGT", k=n))
        w = n * 10**r.uniform(-2, 0)
        p = 1 / (50, 80, 120)[i % 3]
        b = "".join(r.choice("ACGT".replace(x, "")) if r.random() < p else x for x in a)
        f = (.5, .5, .33, .5, .2, .5, .5, .1)[i % 10] if i % 10 < 8 else 0
        paths = [(a, 1-f), (b, f)]
        if i % 10 == 8:
            c = "".join(r.choice(z) for z in zip(a, b))
            paths = [(a, .45), (b, .45), (c, .10)]
        if i % 10 == 9:
            paths = [(a, 1)]
        for j, (seq, share) in enumerate(paths):
            print(f">g{i}_{j}", seq, sep="\n", file=fa)
            print(f"g{i}_{j}", w * share, sep="\t", file=weights)
```

Use a release build. Repeat for `se` and `pe`, changing the seed for the
second set. The simulator adds 0–100 bases of insert jitter and uses Q40.
Supply R1 alone for SE and both ends for PE.

```sh
mintx simulate -o se --seed 158 --transcript-fasta truth.fa --expression-tsv weights.tsv \
  --read-len 100 --error-rate 0.003 --fragments 1000000 --frag-mean 100
mintx simulate -o pe --seed 158 --transcript-fasta truth.fa --expression-tsv weights.tsv \
  --read-len 100 --error-rate 0.003 --fragments 500000 --frag-mean 175
mintx assemble -t 4 -1 se_1.fq -o se/tx.fa --gfa se/graph.gfa \
  --profile-out se/raw.json --phased-out se/derived.fa
mintx assemble -t 4 -1 pe_1.fq -2 pe_2.fq -o pe/tx.fa --gfa pe/graph.gfa \
  --profile-out pe/raw.json --phased-out pe/derived.fa
```

Project each primary record once, testing both orientations. Index 19-mers
at source offsets 0, 11, 22, … unique to one source family and offset.
Require ≥3 matching words at a common offset and orientation, a runner-up
below 15% of the top vote, full containment and ≤max(2, floor(length/100))
bases outside the source alleles. In two-parent families score adjacent
truth SNPs with both primary bases recognized. Count distinct exact source
recoveries at ≥90% length and at full length separately.

| Reads and seed | Pairs | Switches primary → derived | Added | Exact ≥90% | Exact 100% |
|---|---:|---:|---:|---:|---:|
| SE 158 | 57,117 | 8,047 → 7,906 | 18 | 394 → 396 | 1 → 1 |
| SE 609 | 59,849 | 8,369 → 8,207 | 12 | 408 → 410 | 0 → 0 |
| PE 158 | 55,901 | 6,063 → 5,909 | 16 | 878 → 917 | 115 → 121 |
| PE 609 | 58,677 | 6,095 → 5,943 | 8 | 922 → 964 | 86 → 91 |

Across runs, 132,991 eligible links yielded 708 substitutions in 614 of
27,853 records. All 17,329 changed 26-mer occurrences had a raw end match.
No exact recovery was lost. No mapped monomorphic control changed. Of the
three-path controls, 44 records changed without losing an exact source
match. SE switches at 26–75 bases fell from 5,156 to 4,863, but at 101–150
they rose from 3,593 to 3,602. PE switches at 76–250 fell from 5,099 to
4,965. In total 663 switches were removed and 54 introduced. Of the changed
two-parent records, 421 moved closer to the nearest source in Hamming
distance, 116 moved farther away and 33 stayed at the same distance.

**Why protect neighboring blocks?** An additional stress test used two sets
of 600 synthetic families with shared exons, 35–130 base internal deletions,
similar copies and minor expression shares down to 0.5%. The SE and PE runs
used the same library sizes and simulator options as above with truth/read
seeds 432105/1810 and 743019/3124. An early version changed a 270-base
record matching a rare source. Three pairings on a neighboring SNP pair
revealed local ambiguity. The regression is in
[`a_third_pairing_protects_the_incident_block`](../src/phase/tests.rs).

Freezing both blocks for any third observation preserved all 5,181 exact
primary record matches across those stress tests. Requiring repeated
observations for that **additional** veto also preserved all 5,181 and
added 38 exact matches instead of 31. In the table's four runs the stricter
veto removed 583 switches, introduced 48 and added 59 near-full recoveries.
The selected rule added 85 near-full recoveries in this earlier development
simulation with simplified expression. The synthetic release comparison
below measured how reusing placements affected runtime and memory.

### Focused release comparison

Keep two source copies, or build the first binary before editing and reuse
the same directory for the second build. The original and accelerated source
inventories are the two pins in [the control builder](../bench/diversity_ablation.py).
No Git metadata is required. Use
absolute paths in `before_src` and `after_src`, a trusted toolchain on
`PATH`, cached dependencies and a temporary root outside either tree.

```sh
set -eu
umask 077
work=$(mktemp -d "${TMPDIR:-/tmp}/mintx-replay.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir "$work/tmp"
export TMPDIR="$work/tmp" CARGO_INCREMENTAL=0 CARGO_NET_OFFLINE=true
build_snapshot() (
    cd "$2"
    export CARGO_TARGET_DIR="$work/target-$1"
    cargo build --locked --offline --release --bin mintx
    cp "$CARGO_TARGET_DIR/release/mintx" "$work/$1"
)
build_snapshot before "$before_src"
build_snapshot after "$after_src"
cd "$work"
mkdir large medium small mono
```

Run the Python truth generator in **Development simulation** above from
scratch in each directory, using Python 3.11 and seed 7531 each time. Use
2,000 families for `large`, replace `range(2000)` with `range(750)` for
`medium`, `range(8)` for `small` and `range(250)` for `mono`. Only for `mono`,
use `enumerate([(a, 1)])` in place of `enumerate(paths)` to keep just the
first parent while preserving the random draws. Return to `$work`.

```sh
simulate_reads() (
    cd "$1"
    "$work/before" simulate -o "$2" --seed 158 --transcript-fasta truth.fa \
        --expression-tsv weights.tsv --fragments "$3" --read-len "$4" \
        --frag-mean "$5" --error-rate "$6"
    gzip -n -6 "$2"_1.fq "$2"_2.fq
)
for pair in large:1000000 medium:300000 small:1500; do
    simulate_reads "${pair%:*}" se "${pair#*:}" 100 100 0.003
    simulate_reads "${pair%:*}" pe "${pair#*:}" 101 175 0.003
done
simulate_reads mono se 120000 100 100 0
```

Time the whole assembly process including primary output and requested
sidecars. Supply R1 alone for SE. The two binaries share the same gzip
files. Warm each binary once, then alternate before/after and after/before
pairs in fresh directories. Because the profile-only and memory-limited
controls were noisy, repeat their warmups and add six pairs each. Pool all
measured pairs, including the original controls. Run this Python 3.11 code
from `$work` on macOS. On Linux divide `ru_maxrss` by 1024 instead of 2²⁰.

```python
import gzip, os, subprocess, tempfile, time
from pathlib import Path
from statistics import median

root = Path.cwd()
shared = {}

def compare(folder, layout, threads, pairs, extra, followup=0):
    args = ["assemble", "-t", str(threads), "-1", root/folder/f"{layout}_1.fq.gz"]
    if layout == "pe":
        args += ["-2", root/folder/"pe_2.fq.gz"]
    args += ["-o", "primary.fa", "--no-default-outputs", *extra]
    rows = {"before": [], "after": []}
    names = {"primary.fa", "stdout", "stderr"}
    if "--profile-out" in extra:
        names.add("raw.json")
    if "--phased-out" in extra:
        names.add("alt.fa.gz")
    expected = None
    rounds = list(range(pairs + 1))
    if followup:
        rounds.extend(range(followup + 1))
    for i in rounds:
        for version in (rows if i % 2 else reversed(rows)):
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                d = Path(tmp)
                with (d/"stdout").open("wb") as out, (d/"stderr").open("wb") as err:
                    start = time.perf_counter_ns()
                    with subprocess.Popen([root/version, *args], cwd=d, stdout=out,
                                          stderr=err, stdin=subprocess.DEVNULL) as proc:
                        _, status, usage = os.wait4(proc.pid, 0)
                        proc.returncode = os.waitstatus_to_exitcode(status)
                        wall = (time.perf_counter_ns() - start) / 1e9
                assert not proc.returncode, (d/"stderr").read_text()
                products = {p.name: p.read_bytes() for p in d.iterdir()}
                assert products.keys() == names
                phase_lines = products["stderr"].count(b"mintx phase: ")
                assert phase_lines == int("--phased-out" in extra)
                same_input = shared.setdefault((folder, layout), {})
                for name in names - {"stderr"}:
                    assert same_input.setdefault(name, products[name]) == products[name]
                if phase_lines:
                    line, = (s for s in products["stderr"].splitlines()
                             if s.startswith(b"mintx phase: "))
                    assert same_input.setdefault("phase", line) == line
                    fields = dict(w.split("=", 1) for w in line.decode().split()[2:])
                    assert len(fields) == 22
                    assert int(fields["placed"]) > 0
                    assert (int(fields["changed"]) == 0) == (folder == "mono")
                    assert gzip.decompress(products["alt.fa.gz"]).count(b">") == int(fields["records"])
                if expected is None:
                    expected = products
                    print(products["stderr"].decode())
                assert products == expected
                if i:
                    cpu = usage.ru_utime + usage.ru_stime
                    rows[version].append((wall, cpu, usage.ru_maxrss / 2**20))
    print(folder, layout, threads, extra)
    for name, runs in rows.items():
        print(name, *map(median, zip(*runs)))
    print("paired wall ratio", median(b[0]/a[0] for a, b in zip(*rows.values())))

profile = ["--profile-out", "raw.json"]
phase = ["--phased-out", "alt.fa.gz"]
for layout in ("se", "pe"):
    compare("large", layout, 4, 8, profile + phase)
for layout in ("se", "pe"):
    compare("medium", layout, 1, 4, profile + phase)
    for extra in ([], phase, profile + phase):
        compare("medium", layout, 4, 4, extra)
    compare("medium", layout, 4, 4, profile, followup=6)
    compare("medium", layout, 4, 2, profile + phase + ["--max-memory", "1G"], followup=6)
    compare("small", layout, 4, 6, profile + phase)
compare("mono", "se", 4, 6, profile + phase)
```

Measured on arm64 macOS (Darwin 27.3.0), rustc 1.100.1 with the repository
release profile, Python 3.11.17 and Apple gzip 487.60.2. Arrows show medians
before → after, excluding warmups. CPU is user plus system time across all
threads. RSS is the median of per-process peaks. The final column is the
median **within-pair** wall ratio, which can differ from dividing the
two medians. “Both” requests profile and phase. The 1G rows use `--max-memory 1G`.

| Data | Input | `-t` | Sidecars | Pairs | Wall s | CPU s | Peak MiB | Wall ratio |
|---|---|---:|---|---:|---:|---:|---:|---:|
| large | SE | 4 | Both | 8 | 22.911 → 11.980 | 19.636 → 16.302 | 227.8 → 257.6 | 0.503 |
| large | PE | 4 | Both | 8 | 32.136 → 14.833 | 34.323 → 27.408 | 278.8 → 299.2 | 0.463 |
| medium | SE | 4 | Both | 4 | 3.617 → 1.690 | 4.200 → 3.126 | 126.0 → 133.7 | 0.470 |
| medium | PE | 4 | Both | 4 | 6.003 → 3.020 | 7.227 → 5.688 | 152.4 → 163.2 | 0.500 |
| medium | SE | 1 | Both | 4 | 4.709 → 3.902 | 4.541 → 3.603 | 121.2 → 130.5 | 0.817 |
| medium | PE | 1 | Both | 4 | 8.355 → 5.796 | 7.823 → 5.757 | 147.8 → 157.3 | 0.731 |
| medium | SE | 4 | Phase | 4 | 4.420 → 2.225 | 5.160 → 4.036 | 120.7 → 129.2 | 0.503 |
| medium | PE | 4 | Phase | 4 | 6.032 → 2.892 | 7.299 → 5.979 | 149.8 → 155.2 | 0.485 |
| medium | SE | 4 | None | 4 | 0.361 → 0.347 | 0.942 → 0.911 | 68.7 → 70.1 | 0.972 |
| medium | PE | 4 | None | 4 | 0.678 → 0.684 | 1.915 → 1.929 | 101.7 → 101.3 | 0.993 |
| medium | SE | 4 | Profile | 10 | 0.967 → 1.015 | 1.620 → 1.641 | 92.6 → 92.7 | 0.983 |
| medium | PE | 4 | Profile | 10 | 2.583 → 3.078 | 3.793 → 3.989 | 123.2 → 123.4 | 0.977 |
| medium | SE | 4 | Both, 1G | 8 | 3.562 → 3.537 | 4.076 → 4.036 | 116.5 → 120.3 | 0.989 |
| medium | PE | 4 | Both, 1G | 8 | 6.814 → 6.835 | 7.874 → 7.945 | 145.8 → 147.8 | 1.025 |
| mono | SE | 4 | Both | 6 | 0.668 → 0.540 | 0.752 → 0.750 | 52.7 → 56.2 | 0.809 |
| small | SE | 4 | Both | 6 | 0.034 → 0.030 | 0.033 → 0.031 | 14.7 → 14.7 | 0.899 |
| small | PE | 4 | Both | 6 | 0.058 → 0.052 | 0.057 → 0.055 | 24.4 → 24.6 | 0.906 |

All 246 invocations, including 42 warmups and 102 measured pairs, matched the corresponding
products byte for byte. This included the compressed alternative, primary
FASTA, profile JSON, stdout and stderr with all 22 phase fields when
requested. We also checked agreement across thread counts and compatible
flag combinations. For one million fragments, SE placed 998,406 and
changed 152 records (178 substitutions). PE placed 996,581 and changed
132 records (156 substitutions). The monomorphic control placed 119,854
but had no candidates and needed no link pass.

For the million-fragment runs the accelerated build was faster in all
16 pairs. Median paired wall time fell 49.7% for SE and 53.7% for PE.
Median peak RSS rose 29.8 and 20.4 MiB respectively. Total process peaks
also include worker buffers, allocator overhead and other stages. The
single-thread comparison on 300,000 fragments isolates the reuse benefit
without workers. Explicit memory budgets retain the streaming path.

The first two memory-limited PE pairs had a median ratio of 1.32 and
the next six had 0.97. To check reproducibility, we rebuilt both snapshots
in fresh directories, regenerated identical inputs and repeated all 246
invocations. Output checks and all phase counters agreed again. The
million-fragment wall ratios were 0.471 for SE and 0.426 for PE. Profile
alone gave 1.009 and 0.986, and the 1G runs gave 0.936 and 1.000.

The repeat also gave 1.191 for medium PE with both options off, compared
with 0.993 initially. We followed up with the same warmup and pairing
procedure, calling `compare(folder, layout, threads, pairs, [])` for the
rows below. All 186 further invocations matched the original primary
outputs. CPU ratios here are also medians of individual paired ratios.

| Data | Input | `-t` | Pairs | Wall ratio | CPU ratio | Peak MiB before → after |
|---|---|---:|---:|---:|---:|---:|
| medium | SE | 4 | 32 | 0.970 | 0.975 | 69.9 → 70.1 |
| medium | PE | 4 | 32 | 1.083 | 1.020 | 102.3 → 102.7 |
| large | SE | 4 | 8 | 0.988 | 0.992 | 154.1 → 155.8 |
| large | PE | 4 | 8 | 1.040 | 1.002 | 257.0 → 256.1 |
| medium | PE | 1 | 8 | 1.049 | 0.995 | 97.1 → 96.5 |

No placement or cache code runs with phasing off. The PE wall differences
remain uncertain. For example, the original medium PE four-thread median
varied from 0.678 to 1.468 s, and paired ratios in the 32-pair run ranged
from 0.67 to 1.62. Short runs, host load and filesystem caching can move
these estimates. This comparison covers synthetic inputs on a single host.
It does not establish performance on other libraries or validate any
biological decision independently.

### Checking fallback at the full cache limit

For a separate output check, insert the following FASTQ fragments after
the first 100,000 fragments of each medium input. Recompress and run the
same assembly with both sidecars. Use Python 3.11 `r = random.Random(17031)`
and successive calls to `"".join(r.choices("ACGT", k=n))` to make a
630-base suffix followed by four independent 705-base prefixes. Append
the same suffix to each prefix. Use Q40 throughout the inserted data.

* Insert 820,000 copies of the fragment starting at suffix offset 307
  (zero based), then tile all four transcripts from start zero in steps
  of two, keeping complete fragments. Use 76 bases for SE or the inward
  76-base ends of a 155-base fragment for PE.
* Check all four matching targets in the primary. The repeated ends'
  19-mers each occurred exactly four times across both strands. The
  repeated decisions alone need over 27 million bytes, exceeding 24 MiB
  before the last 200,000 medium fragments.
* Compare the original four-thread release against the new one at one
  and four threads and at four threads with `--max-memory 1G`. The full
  files, stdout and stderr matched for both layouts. SE placed 1,121,688
  of 1,122,520 fragments and changed 78 records. PE placed 1,120,703 of
  1,122,364 and changed 51.

## Local sources and file inventory

* [Graph path selection](v3.md#how-paths-are-selected), [existing graph rescue](../crates/mintx-v3/src/paths/phase.rs),
  [sample validation](sample.md#resume-and-validation), [readers](../crates/mintx-io/src/reads.rs),
  [atomic output](../crates/mintx-io/src/output.rs) and [syncmers](../crates/mintx-kmer/src/syncmer.rs).
* [Shared raw replay](../src/profile/raw.rs), [window statistics](../src/profile/windows.rs),
  [relative models](../src/profile/spectrum.rs) and [model controls](../src/profile/spectrum_tests.rs).
* [Experiment driver](../src/phase.rs), [placement](../src/phase/anchors.rs),
  [observations](../src/phase/evidence.rs), [path choices](../src/phase/solve.rs)
  and [catalog protection](../src/phase/protect.rs).
* [Known paths](../src/phase/tests.rs), [simulator](../src/simulate.rs) and
  [end-to-end CLI checks](../tests/cli_phase.rs).
* New files for the replay optimization are [`src/phase/replay.rs`](../src/phase/replay.rs),
  [`src/phase/parallel.rs`](../src/phase/parallel.rs) and
  [`src/phase/replay_tests.rs`](../src/phase/replay_tests.rs).
