# MinTx v3 paired mRNA-seq with k shortened by four

**Keep automatic k.** Across 15 public libraries, short k gave 18 of the
1,083 screened misses a reciprocal 90% alignment but removed the last
such alignment for 15 of the 236 old low-expression positives. Independent
low90 stayed at **233**. Low95 fell from 98 to 96. The shorter setting
emitted 7,176 more records, lost 116 all-expressed one-to-one matches
at 90%, reduced F1 and increased split-alignment warnings. Pooling both
outputs offers some complementary matches at a high cost in duplicates.
I would adopt neither the override nor a pooled output.

## Recovery on 15,761,789 pairs

The unit is a library and transcript ID. Counts below pool results from
separate matchings within libraries. An edge means a qualifying alignment
to any one record. The two middle columns count IDs gaining their first
or losing their last edge at that threshold. The last column imposes
one-to-one matching independently in each arm and cohort.

| Targets and coverage | IDs with edge, auto → short | Gained | Lost | One-to-one, auto → short |
|---|---:|---:|---:|---:|
| All expressed, 90% | 11,739 → 11,619 | 758 | 878 | 11,116 → 11,000 |
| All expressed, 95% | 4,950 → 4,935 | 390 | 405 | 4,760 → 4,746 |
| Low, 90% | 236 → 239 | 18 | 15 | 233 → 233 |
| Low, 95% | 100 → 99 | 6 | 7 | 98 → 96 |

There were 234,507 expressed IDs and 62,454 low IDs. At 90%, pooled
all-expressed precision fell from 4.76076% to 4.57061%, recall from
4.74016% to 4.69069% and **F1 from 4.75044% to 4.62987%**. At 95% the
corresponding values were 2.03861% → 1.97201%, 2.02979% → 2.02382%
and 2.03419% → 1.99758%. Match90 rose in eight libraries and fell in
seven. F1 at 90% fell in ten. Low90 rose in four, fell in three and
stayed unchanged in eight. The [15 sample rows](evidence/v3_low_expression_short_k.tsv)
give both arms including null results.

| Libraries | Screen gains | Old low90 edges lost | Low90 | Low95 | Match90 | Match95 | F1 at 90% |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arabidopsis, 11 | 8/726 | 9/104 | 103 → 102 | 37 → 37 | 6,641 → 6,498 | 2,015 → 1,990 | 3.694% → 3.558% |
| Drosophila, 4 | 10/357 | 6/132 | 130 → 131 | 61 → 59 | 4,475 → 4,502 | 2,745 → 2,756 | 8.255% → 8.189% |

| k | Syncmer s | Libraries | Screen gains | Old low90 edges lost | Δ low90 | Δ match90 | Δ outputs |
|---|---|---:|---:|---:|---:|---:|---:|
| 23 → 19 | 15 → 11 | 2 | 5/188 | 2/23 | +3 | −75 | +1,246 |
| 25 → 21 | 17 → 13 | 8 | 4/654 | 8/85 | −4 | −67 | +4,867 |
| 31 → 27 | 23 → 19 | 5 | 9/241 | 5/128 | +1 | +26 | +1,063 |

These groups differ in read length, species and depth. SRR27930027
alone supplied all nine gains at 31 → 27 and lost five edges, with
low90 up one. SRR15294172 supplied all five gains at 23 → 19, with
low90 up three and match90 down 91. SRR11214545 gained one and lost
four low edges, with low90 down three. The first two libraries explain
14/18 gains. These results give little basis for choosing k by subgroup.

### Why more low edges gave no more matches

Of the 221 old positives retaining an edge, 216 stayed assigned, two
stayed unassigned, one entered the assignment and two left it. All 15
that lost an edge had been assigned. Of 18 newly hit IDs, 16 entered
the assignment and two faced competition. That makes **17 in and 17
out** under the frozen low90 tie rule. The deficit from competition
grew from three to six. The assignment can vary among maximum matchings.

The [33 changes](evidence/v3_low_expression_short_k_targets.tsv)
include SRR27930027 `FBtr0301730` and `FBtr0309863`. Both have their
best short-k hit on tx13257, both reach 95%, and only the latter is in
the chosen low90 assignment. Five of the 18 new edges also passed 95%
and five of the 15 losses previously passed 95%. Among IDs retaining
a 90% edge, one gained a 95% edge and two lost one.

## Which screened misses responded?

I froze the [prior base-union screen](v3_low_expression_coverage.md)
at **baseline k**. It requires ≥90% of reference bases covered by
observed canonical exact words from the two raw mates, allowing gaps
and counting overlapping bases once. All 18 new positives were in this
group (1.66% of 1,083). None of the other 61,135 baseline negatives
gained an edge. All 15 losses were among the 218 old positives passing
the same screen. The other 18 positives retained their edge.

| Baseline transition evidence among misses | IDs | New 90% edge | In low90 assignment | New 95% edge |
|---|---:|---:|---:|---:|
| Built transition spans cover <90% | 314 | 1 | 1 | 0 |
| Built spans cover ≥90% but no 90% chain | 747 | 16 | 14 | 5 |
| 90% chain lost at ratio pruning | 6 | 0 | 0 | 0 |
| 90% chain survives simplification | 16 | 1 | 1 | 0 |
| Total | 1,083 | 18 | 16 | 5 |

There were no untestable chains or chains first lost at later pruning.
Of the 1,061 with an incomplete chain at construction, **17 gained an
edge and 1,044 still lacked one**. Dispersed built evidence accounts
for most gains, but only 16 of 747 such misses responded. This trial
does not measure restoration of a specific transition at the new k.
The same ID can benefit or suffer from changes in repeats, pruning,
path selection or ends. A break in a reference chain is compatible with
recovery. Ten of the lost positives were in the broken group, two in
the sparse group and three in the intact group.

| Original raw evidence | Screened misses | Gained 90% | In low90 | Gained 95% | Old positives lost / passing |
|---|---:|---:|---:|---:|---:|
| 90% union at ≥2 pair ordinals per word | 251 | 11 | 9 | 5 | 11/160 |
| Any catalog-unique observed word | 791 | 13 | 12 | 3 | 13/168 |
| Any unique word seen in ≥2 pairs | 183 | 3 | 2 | 2 | 3/31 |
| Two-pair union plus such a word | 62 | 2 | 1 | 2 | 2/26 |
| Earlier continuous exact screen | 27 | 1 | 1 | 0 | 4/36 |

These overlapping subsets use the original definitions. The
higher-specificity group of 183 includes **three** gains, all on
SRR27930027 and all in the broken group. The IDs are `FBtr0075206`,
`FBtr0301732` and `FBtr0309863`. The last two also pass the two-pair
union. Neither of the two misses with 90% coverage from catalog-unique
words gained an edge, including the one also reaching 90% with replicated
unique words. A unique word alone cannot establish whole-isoform support.
A two-pair union can still include shared sequence.

Among misses with no internal uncovered gap, 7/145 gained an edge.
With gaps capped at five bases the count was 11/235, and at k bases
14/449. None of the [52 unused-bridge IDs](v3_low_bridge_retry.md)
gained an edge. For the [27 exact cases](v3_low_expression_attrition.md)
the lone gain was a path case, SRR15294172 `AT1G25150.2`, from 89.95%
to 92.17% target coverage. Its baseline chain was intact. The other
eight path cases, five construction cases, six simplification cases and
seven output cases remained negative.

The prior alignment strata give a second partition. Gains were 15/700
query-only, 1/19 reference-only, 1/153 partial and 1/211 with no
identity/length-qualified alignment. Some changes barely crossed a
threshold. DRR016127 `AT1G07320.2` fell from 90.15% to 89.90% target
coverage. Others were larger. SRR5285482 `AT1G71920.2` rose from
43.93% to 99.59%, while DRR016127 `AT5G36170.3` fell from 94.75% to
54.16%. These compare best reported hits in separate outputs.

## Size, warnings and pooling

Every library emitted more records. Total output grew from 233,492
to 240,668 (+3.07%) and from 168,343,109 to 172,745,683 bases (+2.62%).
ORF branch additions rose from 153 to 212. Auto correction ran in 11
libraries. Overlap mode was standard in 13 and noisy in two. The same
five libraries used disk in both arms, with 224,157,940 → 241,931,185
fragment bytes written. All reported deep support. Extra high-depth
incomplete rejections changed from 2,626 to 2,532.

| Query screen | Auto | Short | Fraction of records, auto → short |
|---|---:|---:|---:|
| At least 90% query coverage | 190,530 | 195,086 | 81.600% → 81.060% |
| Reciprocal 90% to any expressed ID | 15,717 | 15,592 | 6.731% → 6.479% |
| Split | 1,594 | 1,826 | 0.683% → 0.759% |
| Split with both MAPQ ≥5 | 956 | 1,082 | 0.409% → 0.450% |
| Cross-gene conflict | 3,518 | 3,498 | 1.507% → 1.453% |

The split increase was concentrated in Arabidopsis (+220 of +232).
Conflicts rose by 51 there and fell by 71 in Drosophila. A higher
split count warrants caution without establishing a chimera rate.

| Sensitivity estimate | Records | Match90 | Match95 | Low90 | Low95 | All-expressed F1 at 90% |
|---|---:|---:|---:|---:|---:|---:|
| Pool, distinct query IDs | 474,160 | 12,399 | 5,312 | 252 | 105 | 3.49925% |
| Pool after exact/RC collapse | 349,601 | 12,045 | 5,210 | 250 | 104 | 4.12424% |

Neither individual assembly contained exact or reverse-complement
duplicates. **124,559** sequences occurred in both arms within a library.
The pooled gain of 1,283 match90 exceeds the 758 newly hit targets
because extra queries can relieve competition, even with identical
sequence. Collapse removes 354 of the pooled matches and two low90
matches. Even then 116,109 additional distinct sequences buy at most
929 more match90 and 17 more low90 than auto in these graphs. The
lower F1 and remaining redundancy make a simple union unattractive.

## Paired costs

| Workload | Wall seconds, auto → short | CPU seconds | Peak MiB |
|---|---:|---:|---:|
| SRR11214545 | 5.233 → 5.289 (+1.07%) | 14.081 → 14.185 (+0.74%) | 698.2 → 651.9 (−6.64%) |
| SRR27930027 | 5.400 → 5.426 (+0.48%) | 14.334 → 14.489 (+1.08%) | 611.1 → 615.2 (+0.66%) |
| Panel, sum of times and maximum RSS | 71.015 → 75.580 (+6.43%) | 167.015 → 173.997 (+4.18%) | 1,623.4 → 1,570.8 (−3.24%) |

Each library ran serially on the same host with a full warmup per arm
then four measured pairs for each library named above and one for each
of the other 13. The first timed arm alternates by frozen sample index.
Reverse the order every round including warmup. The TSV gives the first
timed arm, individual series in order and per-arm medians. Changes use
ratios of medians. Wall time covers launch through wait including assembly,
FASTA and report I/O. CPU is user plus system and peak RSS uses Darwin
wait4 bytes divided by 2²⁰. Exclude builds, probes, digesting, alignment
and scoring. There was no idle-load gate.

Short k took longer in 12 libraries and used more CPU in 14. The two
single-pair cases SRR12141748 and SRR5262995 account for 77% of extra
wall time and 67% of extra CPU. Both used disk. In SRR12141748 unitigs
rose from 1,575,065 to 1,788,141 while wall time rose from 16.10 to
18.54 seconds. This was the peak RSS library in both arms. RSS rose in
nine libraries despite a lower panel maximum. Paired wall changes ranged
from +0.74% to +1.36% on SRR11214545 and −1.10% to +1.50% on SRR27930027.
The sparsely repeated costs and variable RSS do not establish a general
slowdown of that magnitude or a memory saving.

## Trial definition and checks

I compared the same unmodified MinTx 0.3.11 release executable with and
without one CLI override. The base call was

```sh
mintx assemble -1 R1 -2 R2 -t 4 -o FASTA --report REPORT --scratch-dir TMP
```

The candidate added only `-k K`. I subtracted four from the saved auto k
so either arm could go first, then verified that auto k afresh on every
base run. All reductions fit the supported odd range of 15–31. The driver
would use 15 at auto 17 and fail at 15, where no shorter value is allowed.
No sweep or per-library tuning was done. The assembly commands receive
only reads and ordinary settings. Neither probe nor retry code is in the
comparison executable. Reference, expression and diagnostic information
are used for evaluation only.

The [input code](../crates/mintx-v3/src/input.rs) selects correction
before choosing k. Manual k bypasses the automatic read-length rule.
I checked the reported input bases, overlap mode, number of merged pairs,
adapter clipping, correction choice and numbers of corrected bases and
reads for equality across arms. The [syncmer length](../crates/mintx-v3/src/lib.rs)
s = k − 8 changes with k. So do span bounds in
[pruning](../crates/mintx-v3/src/simplify.rs), overlap limits in
[bridging](../crates/mintx-v3/src/paths/bridges.rs) and support tests
using length − k in [path inference](../crates/mintx-v3/src/paths.rs).
This end-to-end test cannot isolate the effect of a graph transition.
The minimum output length stayed at 150, with eukaryote mode, ORF
branches on, extension off, code 1, ATG starts and both optional
short-fragment flags off. High-depth support and fragment storage stayed
automatic. The sample rows give the realized `deep_support` flag, the
count of extra incomplete rejections, memory or disk use, fragment bytes
written, graph nodes, edges, unitigs and ORF branch additions.

### Recovery and warnings

I used [libraries(), REFS and score](../bench/orf_default_comparison.py)
and the [frozen branch rows](evidence/v3_orf_default_comparison.tsv).
[The original checks](../bench/low_expression_attrition.py) pin SHA-256
of that TSV, both compressed cDNA references and the supplied
`work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2`. Each library's input
hash covers the two compressed mates in order followed by Salmon quant.sf.
The driver checks the expression counts, input read count, full base
FASTA hash including headers, number of records, ORF additions and all
three frozen matching counts. Each arm must reproduce its own warmup
FASTA bytes by digest and all non-time report fields on every repeat.
The final FASTAs must have consecutive tx IDs and the reported record
and base totals. Record order and sequence can differ between arms.

Minimap2 2.30-r1287 aligns each complete FASTA separately to the same
species index using `-t 4 -x asm5 -c --secondary=yes -N 20`. Include
reported secondary alignments. Require block length ≥100 and identity
≥95%. An edge needs one alignment covering ≥90% or ≥95% of **each**
sequence by coordinate span. No stitching. I cross-checked the graphs
against the original scoring function at its three endpoints. For each
library and threshold, solve maximum one-to-one matching separately for
all Salmon TPM ≥1 and for 1 ≤ TPM <5. Pool the counts, keeping repeated
IDs in different libraries separate. A hit counts a target with at least
one edge, regardless of competition. Gains and losses compare those sets.
For low90 I also track the change in one reproducible maximum assignment
using the [original lexical tie rule](../bench/low_expression_stages.py).
A change of assignment alone need not mean an edge changed.

Precision is matches / outputs, recall is matches / eligible and F1 is
twice the matches divided by outputs plus eligible. I use all-expressed
matches for these metrics. Salmon eligibility, catalog completeness,
secondary reporting limits, shared isoforms and small changes around
a cutoff can all affect them. These 15 libraries also motivated the
trial. They provide no independent validation for a change of default.

For the union, pool the two **edge graphs** using (arm, query ID) keys
within each library and solve each matching again. In the duplicate
sensitivity check, collapse sequences equal on either strand and give
the merged query the union of its reported edges. Even this can retain
near-duplicates and combine slightly different reported placements.
The union is an upper estimate for selection from the observed records
under these alignments. It does not evaluate an assembly or a practical
method of choosing records.

I reused the [bridge audit](../bench/low_bridge_retry.py) for query
warnings. All use distinct queries and the same identity and block floor.
`aligned` accepts any such catalog hit. `q90` requires 90% of the query,
`bi90` also requires 90% of a catalog target and `expressed` further
requires TPM ≥1. `conflict` means q90 hits to multiple genes, using the
catalog gene tag or the transcript ID before the first dot. `split`
requires two hits to different genes or strands, each spanning at least
max(100, min(200, floor(query length / 4))) query bases, overlapping by
at most 25% of the shorter span. `split5` adds MAPQ ≥5 on both. These
flags can include real shared sequence and miss misassemblies.

### Files and reproduction

The five new files are [this report](v3_low_expression_short_k.md),
[per-library results](evidence/v3_low_expression_short_k.tsv),
[changed low90 IDs](evidence/v3_low_expression_short_k_targets.tsv),
[the comparison driver](../bench/low_expression_short_k.py) and
[focused tests](../bench/test_low_expression_short_k.py).
The only edits to previous files remove single spaces on blank context
lines in [the probe patch](../bench/low_expression_probe.patch) and
[the retry patch](../bench/low_bridge_retry.patch).

In the sample TSV, unprefixed assembly and accuracy fields are candidate
totals and `base_` denotes auto. Resource and hash columns explicitly
name both arms. For suffixes `90`, `95`, `_low90` and `_low95`,
`hits`, `gained` and `lost` describe edge-bearing IDs, `union` and
`dedup` are pooled matching counts. `lost_low_edges` repeats `lost_low90`.
`gained_assigned` and `lost_assigned` use the low90 assignment.
`duplicates` counts excess copies per canonical sequence within an arm.
`shared_sequences` counts distinct canonical sequences present in both.

`screen_*` gives the original screen denominators and `gained_*` the
IDs acquiring an edge in each stratum. `matched_screen` uses the
independent low90 assignment and `strict_screen` a 95% edge.
The target table lists **all** low90 edge membership changes. A dot in
`bin` means outside the 1,083. For screen members `alignment` is the
prior category, `twice` tests the two-pair union, `unique` and `unique2`
test any unique word and any multiply supported unique word respectively.
`unique90` and `both90` require 90% of bases from those words.
`exact` and `bridge` mark the earlier 27 and 52. `base90` and
`short90` are assignment labels, dots for no edge. The 95 columns are
edge indicators. The two hit fields give the best identity/length-qualified
query ID and fractions covered on query and target, separated by colons.
Rank by the lesser coverage, then target coverage, query coverage and ID.
Fractions are rounded only for display. A dot means no such hit.

Run at the project root on arm64 macOS 27.0.1 with Python 3.14.7,
Rust/Cargo 1.94.0, gzip, patch and the supplied local inputs. All build
targets and intermediate data are temporary. The driver builds with
`cargo build --release --locked --offline -j4 --bin mintx`.

```sh
export PATH="$HOME/miniforge3/envs/biased-coin-rust-arm64/bin:$PATH"
py="$HOME/miniforge3-arm64/bin/python3"
out=$(mktemp -d)
export CARGO_TARGET_DIR="$out/target"

# Rebuild the diagnostic in scratch and freeze its full per-ID listing.
"$py" -BS bench/low_expression_coverage.py --targets "$out/all.tsv" > "$out/coverage.tsv"
cmp docs/evidence/v3_low_expression_coverage.tsv "$out/coverage.tsv"

# Full comparison using that listing. Only the unmodified release is timed.
"$py" -BS bench/low_expression_short_k.py --coverage "$out/all.tsv" \
    --targets "$out/changes.tsv" --details "$out/details.tsv" > "$out/panel.tsv"
cmp docs/evidence/v3_low_expression_short_k_targets.tsv "$out/changes.tsv"

# Standalone, regenerating coverage for this sample.
"$py" -BS bench/low_expression_short_k.py --sample SRR11214545 \
    --targets "$out/one.ids" --details "$out/one.full" > "$out/one.tsv"
awk 'NR==1 || $1=="SRR11214545"' "$out/changes.tsv" | cmp - "$out/one.ids"
awk 'NR==1 || $1=="SRR11214545"' "$out/details.tsv" | cmp - "$out/one.full"

"$py" -BS - "$out" <<'PY'
import csv, sys
from pathlib import Path
def stable(file):
    with open(file) as f:
        return [{k: v for k, v in r.items()
                 if not any(x in k for x in ("wall_s", "cpu_s", "rss_mib"))}
                for r in csv.DictReader(f, delimiter="\t")]
out = Path(sys.argv[1])
saved = stable("docs/evidence/v3_low_expression_short_k.tsv")
assert stable(out / "panel.tsv") == saved
assert stable(out / "one.tsv") == [r for r in saved if r["sample"] == "SRR11214545"]
PY

"$py" -BS -m unittest bench.test_low_expression_short_k bench.test_low_bridge_retry \
    bench.test_low_expression_coverage bench.test_low_expression_attrition \
    bench.test_low_expression_paths bench.test_one_to_one_recovery \
    bench.test_orf_default_comparison
"$py" -BS bench/low_bridge_retry.py --rust-tests
rustfmt --edition 2021 --check bench/low_bridge_retry.rs bench/low_expression_attrition.rs \
    bench/low_expression_stages.rs bench/low_expression_coverage.rs
```

Without `--coverage` the driver regenerates the diagnostic separately
for each requested library, compares its summary and both exact tables,
and discards the probe outputs before benchmarking. With `--coverage`
it checks the digest of the complete 62,454-row listing. Both routes
check the screen strata, positive IDs and low90 assignments.
`--details` includes all screened misses and all low IDs with a hit in
either arm. Use (sample, target) to join to the full coverage listing.

### Verification

All 72 panel assemblies and 30 alignments passed the checks above.
The full coverage rerun reproduced the saved table byte for byte and
checked both exact tables. I joined the 1,319 detail rows back to the
62,454 original IDs. The standalone SRR11214545 command reproduced
141 non-timing fields, 299 detail rows and five change rows. Its wall
delta was +2.52%. The saved table retains the first series. Both trial
builds had release SHA-256
`aa69ec0b2489f424d7d4c1f7b93a5154015b5ac00136ec7a9086f7113930d90c`.
Executable hashes differed from the historical bridge run. All 15
baseline FASTA hashes and counts matched.

The seven focused modules passed 65 tests including rebuilt probe
fixtures. The retry crate passed 173 library tests. Rust formatting and
both patch checks passed. Applying each old and cleaned patch separately
with zero fuzz produced identical sources. The rebuilt retry release
reproduced SRR11214545's candidate FASTA hash and retry flow counts.
Checksums of production sources and prior evidence stayed unchanged.
