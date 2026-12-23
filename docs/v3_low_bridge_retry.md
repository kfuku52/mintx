# MinTx v3 paired mRNA-seq — retrying unused selected bridges

**Keep the current default.** One extra two-sided seed per eligible unused
bridge added **nine** records in **12,556** attempts. None added a reciprocal
90% alignment, even against the entire cDNA catalog. All **52** discovery
bridges were actually tried. Every one retraced a previously filtered
walk and none reached emission. The original walks had already reached
these bridges and failed standard checks.

## Recovery on the 15 libraries

Both arms processed 15,761,789 pairs. All counts below pool library-specific
records or reference IDs. Every library retained its baseline match counts
at both cutoffs and in the independent low-expression matching.

| Cohort | Outputs, base → retry | TPM ≥1 | Match90 | Match95 | Low IDs | Low90 |
|---|---:|---:|---:|---:|---:|---:|
| Arabidopsis, 11 libraries | 166,139 → 166,147 | 193,442 | 6,641 | 2,015 | 52,392 | 103 |
| Drosophila, 4 libraries | 67,353 → 67,354 | 41,065 | 4,475 | 2,745 | 10,062 | 130 |
| Panel | 233,492 → 233,501 | 234,507 | 11,116 | 4,760 | 62,454 | 233 |

All-expressed precision at 90% went from **4.760763% to 4.760579%** and
F1 from **4.750438% to 4.750346%**. Recall stayed at 4.740157%.
The small declines follow directly from the nine extra records. No old
alignment was lost. All 236 low IDs with an edge remained eligible for
matching, including the three in excess of the one-to-one count.
Ten libraries had byte-identical FASTAs and five had a strict append.

### What the retry did

Of 230,634 selected bridges, 54,157 had distinct endpoints and at least
two direct votes. The surviving baseline paths already crossed 41,601
of those. All 12,556 unused pairs received one walk. None of these seeds
came from the sequence-only overlap pass.

| Outcome | All attempts | Discovery bridges | Discovery break observations |
|---|---:|---:|---:|
| Same path previously filtered as incomplete | 5,403 | 29 | 33 |
| Same path below depth | 4,473 | 18 | 20 |
| Same path with weak tail | 1,664 | 5 | 5 |
| Same path below length | 934 | 0 | 0 |
| Same path removed as supported prefix | 2 | 0 | 0 |
| Other rejections | 71 | 0 | 0 |
| Appended | 9 | 0 | 0 |
| Total | 12,556 | 52 | 58 |

The audit recognized **12,476 previously rejected paths (99.36% of
attempts)**, counting once per seed. Of the other 80 attempts, 31 failed
the incomplete check, 28 length, seven depth, three the merge/fork witness
test, one the crossover guard and one the weak-tail check. Nine distinct
seeds reached output, with no additional unused pair traversed incidentally.
Arabidopsis contributed 11,183 attempts and eight additions, Drosophila
1,373 attempts and one addition. The [sample rows](evidence/v3_low_bridge_retry.tsv)
also preserve the zero-addition libraries.

### Why the discovery IDs stayed missing

The [52 IDs](evidence/v3_low_bridge_retry_targets.tsv) span nine libraries.
The 41 plant IDs involved 43 different bridges and the 11 fly IDs involved
nine. Some isoforms share an adjacency and some IDs have two. The trace
matched **52/52** distinct library-specific pairs with identical votes.
**0/52** pairs appeared in appended paths. **0/52** IDs gained an edge
or a match from any record.

The selected overlaps were 6–30 bases. The corresponding rejected walks
were just 151–572 bases (median 308 per distinct bridge). Across 58 break
observations their lengths were 3.3–46.1% of reference length (median
10.1%). These ratios compare lengths only. Even the longest relative
walk was far short of full length.
The earlier transition masks show 5–54 separate post-pruning runs per ID.
Of these 52 IDs, 24 fell below 90% even on the union of built transition
spans and 28 passed that union but lacked a 90% continuous chain.

- In DRR016127, `AT2G17830.1` had 1,478/1,557 covered bases. Its three-vote
  link at offset 802 gave the same 492-base weak-tail rejection with a
  22-base overlap.
- Even the two IDs passing the earlier two-pair union retraced shallow
  paths. SRR27930027 `FBtr0302722` gave 391 bases against 11,704 and
  SRR5285482 `AT4G31480.2` gave 185 against 3,604.

A bridge absent from final paths can have abundant evidence of an earlier
attempt. Retrying it changes neither the other breaks nor the evidence
used to continue the walk. This explains the failed intervention without
identifying a unique cause of each missing transcript. Pooling shared
isoforms can also inflate raw support. The results give little reason
to relax the rejection filters to emit these short walks. No other
intervention was tested.

### Quality of the additions

Eight additions had a length/identity-qualified hit and seven reached 90%
query coverage. The following are single PAF hits maximizing the smaller
of the two coverage fractions, then reference and query coverage, across
the whole catalog. Span numerators count aligned coordinates on each
sequence. A dot means no qualifying hit.

| Sample | New ID | Query span / length | Best cDNA | Reference span / length | MAPQ |
|---|---|---:|---|---:|---:|
| SRR11214545 | tx24989 | 796 / 814 | AT3G54890.1 | 796 / 1,182 | 41 |
| SRR5285482 | tx15140 | 215 / 234 | AT3G04970.1 | 215 / 1,441 | 0 |
| SRR11541883 | tx14797 | 215 / 215 | FBtr0340434 | 215 / 3,942 | 0 |
| SRR5304369 | tx13631 | 294 / 294 | AT1G61730.1 | 295 / 1,545 | 60 |
| SRR5304369 | tx13632 | 707 / 719 | AT1G51850.2 | 707 / 2,955 | 56 |
| SRR5304369 | tx13633 | 243 / 262 | AT2G31955.3 | 243 / 1,485 | 0 |
| SRR5304369 | tx13634 | 268 / 300 | AT5G62680.1 | 268 / 2,382 | 60 |
| SRR5304369 | tx13635 | . / 154 | . | . | . |
| SRR5262995 | tx14831 | 301 / 318 | AT1G69740.1 | 301 / 1,864 | 0 |

The best reference coverage above is 67.3%. These sequences can represent
real fragments. None supplied a complete recovery by the frozen metric.
No exact or reverse-complement duplicates occurred in either arm. Counts
of split candidates (1,594, including 956 at MAPQ ≥5 on both hits) and
cross-gene query conflicts (3,518) were unchanged. Zero flags among nine
additions give little power to assess safety. Partial redundancy, catalog
omissions and ambiguous placements remain possible.

## Paired cost

| Workload | Wall s, base → retry | CPU s, base → retry | Peak MiB, base → retry |
|---|---:|---:|---:|
| SRR11214545, four pairs | 5.207 → 5.247 (+0.78%) | 14.067 → 14.124 (+0.41%) | 684.9 → 638.3 (−6.81%) |
| SRR27930027, four pairs | 5.316 → 5.294 (−0.41%) | 14.116 → 14.089 (−0.19%) | 616.7 → 612.0 (−0.77%) |
| Panel, sum of times and maximum RSS | 70.661 → 70.540 (−0.17%) | 166.452 → 166.216 (−0.14%) | 1,589.3 → 1,621.5 (+2.03%) |

Each library had one full warmup per binary, then four measured pairs
for the two rows above and one pair for each other library (21 measured
pairs total). Alternate the first binary by frozen library index and
reverse the order each round, including warmup. The TSV gives the first
timed binary, raw series in chronological order and medians per arm.
Changes use ratios of medians. The last row uses per-library medians.
The maximum in both arms came from SRR12141748.

Measurements used sequential child processes on the same arm64 Mac
without an idle-load gate. Wall time runs from launch through wait.
CPU is user plus system and RSS is Darwin `wait4` maximum resident bytes
divided by 2²⁰. Timings include assembly, FASTA and report I/O, and the
candidate's ledger and stderr trace. Builds, digest checks, alignment
and scoring are excluded. The rejection map grows with distinct rejected
multi-segment walks, even though traversal is bounded per seed.

Paired wall differences ranged from −1.26% to +1.23% on SRR11214545 and
−0.92% to +0.38% on SRR27930027. RSS differences on SRR11214545 alone
ranged from −13.0% to +20.5% across the four pairs, with stable graph
counts, trace and sequences. Single pairs elsewhere cannot resolve such
noise. Neither a speedup nor a memory saving is established.

## Frozen experiment

I used a single rule, fixed before running the candidate on the panel. The
baseline was this copy of MinTx 0.3.11. Both binaries ran ordinary short-read
paired assembly, four threads, automatic k, eukaryote, ORF branches **on**
and ORF extension **off**, with no ORF or filter flags. No reference,
target list, alignment or Salmon information enters the candidate. The 52
IDs motivated this experiment on the same data, so this is an exploratory
comparison with no independent validation set.

1. After standard paths, minor-arm retries, ORF alternatives and rephasing,
   before releasing link support, freeze the adjacencies of all surviving
   paths. Read the existing reciprocal bridge table without changing it.
   Require distinct segment indices, at least two direct fragment votes
   from `Support::get` and absence of the oriented adjacency in either
   direction. A fragment can connect nonconsecutive segments. A vote need
   not come from opposite mates.
2. Collapse `(a,b)` and `(rev(b),rev(a))` using the assembler's `key`.
   Sort by that canonical pair. Seed `walk(&[a,b])` exactly once per pair
   with both segments marked. This reuses the two-sided extension bounds
   (512 iterations per side), continuation scoring, cycle guards and existing
   supported tandem exception. Spell with the graph's actual clips and
   overlaps. There is no new overlap search, gap filling, recursion or
   feedback from new records to seed selection.
3. Compare the complete oriented walk, also in reverse, with multi-segment
   rejections recorded during ordinary inference. Skip spelling if already
   rejected or if another retry has proposed that path. This still costs
   one walk to discover the path. The ledger retains the last recorded
   reason and length. It covers the normal filter audit, excluding early
   abandoned extensions and ORF-specific searches that never reached it.
   Some proposals outside this ledger may have been visited before.
4. Reject an interior repeated crossover anywhere on the walk or an
   isolated crossover at either seed position. This conservatively drops
   the whole proposal where the ordinary single-seed walk can trim.
   Require the existing nearby merge/fork witness test, the normal
   150-base floor and multi-segment depth test
   `2 × mass ≥ 3 × (length − k)`. Apply the original
   short-walk incomplete and weak-tail checks with the library's own
   limits and high-depth mode. The optional extra shallow filter remains
   off. Single-segment seed and singleton tests do not apply to a linked
   pair. The experiment uses ordinary walk length limits, without the
   separate longer floor specific to minor-arm recovery.
5. Run the existing supported-prefix test jointly, discarding only new
   records it marks. Compare sequences exactly on both strands against all
   old and previously accepted new sequences. Append survivors after ORF
   records in seed order. Keep original IDs, ORF counts and filter accounting.
   Report retry outcomes separately on stderr. This patch targets the
   default paired path and has no production switch. Other modes, bounded
   memory operation and hybrid reads were outside the trial.

### What the two tables count

The [sample TSV](evidence/v3_low_bridge_retry.tsv) gives candidate totals
in `outputs`, `match90`, `match95`, `low90`, `precision90` and `f1_90`.
The corresponding `base_` fields are the unmodified release. The two SHA-256
columns cover the complete uncompressed FASTA files, headers included.
`selected` counts all physical bridges including overlap-only ones. `voted`
requires distinct segments and ≥2 direct votes. `attempted` removes used
adjacencies and `sparse` counts overlap-only seeds among attempts. `flow`
partitions attempts by first disposition. `prior` counts all `prior_*`
outcomes. `rejected + added = attempted`. `traversed` counts attempted
pairs in any appended path, including paths seeded elsewhere.

For the [target TSV](evidence/v3_low_bridge_retry_targets.tsv), I regenerated
the [coverage audit](v3_low_expression_coverage.md) and selected low IDs
without a baseline edge, with ≥90% exact k-mer base union and a selected,
unused, distinct-segment bridge with ≥2 votes across a post-pruning break.
`simplified_runs` counts separate runs of reference transitions. `links`
lists zero-based break offset, two signed one-based segment numbers, votes,
selected flag and original emitted flag, separated by colons. `overlap`,
`status` and proposed `bases` correspond to those observations in order.
A zero length denotes a walk skipped before spelling. The sample columns
`targets` and `bridges` count distinct IDs and canonical pairs respectively.
`bridge_used` counts those pairs crossed by any addition. `crossed` counts
IDs with such a crossing and lists the actual new record IDs in the detail
file. These are topological observations, independent of alignment.
`via_bridge` and `best` give the best hit to that ID from crossing records
and from the entire candidate, respectively. Each lists the query ID,
query coverage and reference coverage. Rank by minimum coverage, reference
coverage, query coverage and ID. Dots denote absence. `edges` counts IDs
with a reciprocal low90 hit and `matched` counts the subset assigned by
the [exact audit's matching rule](../bench/low_expression_stages.py).

### Accuracy and risk measures

The [input manifest and scoring code](../bench/orf_default_comparison.py)
supply `libraries()`, `REFS`, `MM2`, alignment options and `score`.
[Digest checks](../bench/low_expression_attrition.py) pin
[the branch rows](evidence/v3_orf_default_comparison.tsv), both compressed
cDNA catalogs and `work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2`.
For each library compare the SHA-256 of concatenated R1, R2 and Salmon
quantification bytes with its frozen value. Verify expression-group sizes,
input counts, mode, threads, ORF state, baseline FASTA digest and count.
Check stability across warm and measured runs, identical graph counts and
standard filter tallies, and exact preservation of the old FASTA prefix.
Align each complete FASTA separately against the same species index with
minimap2 2.30-r1287, `-t 4 -x asm5 -c --secondary=yes -N 20`. Check the
old PAF bytes as a prefix too. Scoring happens outside timed regions.

Use all reported hits with block length ≥100 and identity ≥95%. A query
and reference form an edge when both coordinate spans in one hit cover
at least 90% (or 95%) of their respective lengths. Use maximum-cardinality
one-to-one matching separately at each threshold for Salmon TPM ≥1 and
independently at 90% for 1 ≤ TPM <5. Pool counts over library-specific
IDs. Precision is match90 / outputs and F1 is 2 × match90 / (outputs +
eligible). These are recovery proxies with a quantification-dependent
denominator. The `*_gain` columns count newly hit IDs before matching
(query IDs for `query90`). `lost` must be zero across all four hit sets.
Preserving all edges also preserves feasibility of the original assignments.

`duplicates` counts records beyond the first per exact sequence or reverse
complement. Any new such duplicate fails the run. The following counts
refer to distinct original (`base_`) or appended (`added_`) query IDs.

- `aligned` has an identity/length-qualified hit. `q90` also covers 90%
  of the query. `bi90` requires both spans against any catalog transcript.
  `expressed` restricts the latter to TPM ≥1, before competition.
- `conflict` has q90 hits to multiple gene IDs. Use the catalog's `gene:`
  tag with the [benchmark fallback](../bench/evaluate_real_rnaseq_assemblies.py)
  to the ID before the first dot. Multiple isoforms of one gene alone
  do not count as conflicts.
- `split` requires two hits to different genes or strands. Each must span
  at least max(100, min(200, floor(query length / 4))) query bases and they
  may overlap by at most a quarter of the shorter span. `split5` also
  requires both mapping qualities ≥5. These cDNA screens can flag shared
  sequence or miss a true chimera. They are limited by alignment reporting
  and cannot establish genomic origin.

## Files and reproduction

All changes are in these seven files.

- [Report](v3_low_bridge_retry.md), [sample evidence](evidence/v3_low_bridge_retry.tsv)
  and [52-ID evidence](evidence/v3_low_bridge_retry_targets.tsv)
- [Driver](../bench/low_bridge_retry.py) and [Python tests](../bench/test_low_bridge_retry.py)
- [Disposable patch](../bench/low_bridge_retry.patch) and
  [Rust module with fixtures](../bench/low_bridge_retry.rs)

Run from this project root. Use the supplied local inputs, gzip, patch,
Python 3.14.7, Rust/Cargo 1.94.0 and arm64 macOS 27.0.1. The driver
creates temporary source and target directories. It builds the baseline
directly from the copy and applies the patch with `patch -s -F0 -p1`
only in the temporary tree containing Cargo.toml, Cargo.lock, src and
crates. It installs the module as `crates/mintx-v3/src/paths/retry.rs`
there. Both builds use separate temporary `CARGO_TARGET_DIR` values
and `cargo build --release --locked --offline -j4 --bin mintx`.
The command for each run is `mintx assemble -1 R1 -2 R2 -t 4 -o FASTA
--report REPORT --scratch-dir TMP`. Progress goes to stderr.

The release executable SHA-256 values recorded on this host were

```text
base       226d52a663b229f616a0dd021b3253e5d98b3df011d6f423a9ebddd252870b64
candidate  de0228ea66b3c48e480103bdcc748755e7a204a8eca75c4afd8916ad3de58012
```

```sh
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
out=$(mktemp -d)
"$py" -BS bench/low_bridge_retry.py --rust-tests
"$py" -BS -m unittest bench.test_low_bridge_retry bench.test_low_expression_coverage \
    bench.test_low_expression_attrition bench.test_low_expression_paths \
    bench.test_one_to_one_recovery bench.test_orf_default_comparison
rustfmt --edition 2021 --check bench/low_bridge_retry.rs bench/low_expression_attrition.rs \
    bench/low_expression_stages.rs bench/low_expression_coverage.rs

# Single library. The first six columns of the compact file supply only
# the discovery cohort. Recompute every outcome from the release runs.
"$py" -BS bench/low_bridge_retry.py --sample SRR11214545 \
    --targets "$out/one.ids" > "$out/one.tsv"

# Full regeneration, including the discovery step.
"$py" -BS bench/low_expression_coverage.py --targets "$out/all.tsv" > "$out/coverage.tsv"
cmp docs/evidence/v3_low_expression_coverage.tsv "$out/coverage.tsv"
"$py" -BS bench/low_bridge_retry.py --coverage "$out/all.tsv" \
    --targets "$out/ids.tsv" > "$out/panel.tsv"
cmp docs/evidence/v3_low_bridge_retry_targets.tsv "$out/ids.tsv"
awk 'NR==1 || $1=="SRR11214545"' "$out/ids.tsv" | cmp - "$out/one.ids"
```

Omit `--coverage` to use the compact cohort for all 15. The input to
`--coverage` is the **full** coverage detail listing. To compare results
while allowing timings to vary, run this in the same shell.

```sh
"$py" -BS - "$out" <<'PY'
import csv
from pathlib import Path
import sys
def stable(file):
    with open(file) as f:
        return [{k: v for k, v in r.items()
                 if not any(x in k for x in ("wall_s", "cpu_s", "rss_mib"))}
                for r in csv.DictReader(f, delimiter="\t")]
saved = stable("docs/evidence/v3_low_bridge_retry.tsv")
out = Path(sys.argv[1])
assert stable(out / "panel.tsv") == saved
assert stable(out / "one.tsv") == [r for r in saved if r["sample"] == "SRR11214545"]
PY
```

For the nine-record table I inspected the retry trace and the new
queries at the end of each temporary candidate PAF. To reproduce that
view during the full run, the following lines can be added in a scratch
copy of the Python driver just after `audit_hits` returns in `evaluate`.
They print the lengths and all PAF hits for the new IDs before cleanup.
Apply the same identity, block and ranking rules as above.

```python
    print(row["sample"], added, file=sys.stderr)
    for h in panel.parse_paf(paf):
        if h["query"] in added:
            print(h, file=sys.stderr)
```

## Checks performed

The full coverage rerun reproduced the saved table byte for byte and
validated both earlier exact tables including all 27 supported IDs.
The full A/B passed the digest, mode, graph, count, trace, prefix and
matching checks for all 15 libraries. I independently joined the 62,454
coverage rows to the compact listing, checked the 58 observations and
recomputed pooled scores and attempt totals. Both builds reproduced
their executable hashes in the single-library rerun. That run reproduced
all non-timing fields and all five SRR11214545 target rows exactly.
The second series gave median RSS 645.4 → 712.7 MiB (+10.43%), reversing
the first series' sign. The saved panel retains the first measurements.

The six focused unittest modules passed 55 tests. The patched v3 crate
passed 173 library tests including three retry tests. A withheld seed
recovered the exact 190-base molecule across a 10-base overlap once.
One vote, prior tail rejection, a 191-base minimum, an already crossed
bridge and duplicate or reverse-complement sequences all blocked additions
as expected. Tests also exercised changed FASTA headers, shared bridges,
missing trace rows, competition and split/conflict cases. Rust formatting
passed. Source and earlier diagnostic checksums remained unchanged.
