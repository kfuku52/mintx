# Transcript ends after crowded-junction recovery

The new default retained **218/218** distinct full-catalog gains from
crowded recovery and regained **2/50** losses, both in Salpingoeca.
Across eight libraries it added 41 one-to-one matches, including 27 in
the seven held out. Mean full bi90 F1 rose 0.0210 percentage points.
Shortening can remove a real long UTR. We saw 16 new sequence losses.

|Current → candidate|Full|Representatives|
|---|---:|---:|
|bi90 matches|25,094 → 25,135|22,151 → 22,196|
|Mean bi90 F1 (%)|11.7020 → 11.7230|13.6536 → 13.6805|
|bi95 matches|14,433 → 14,447|12,646 → 12,663|
|Mean bi95 F1 (%)|6.6997 → 6.7070|7.8593 → 7.8685|
|Partials|86,094 → 86,135|68,029 → 68,053|
|Chimera candidates|1,342 → 1,338|780 → 777|
|Records <300 nt|22,256 → 22,256|19,769 → 19,770|
|Short hits|431 → 431|376 → 376|
|Complete / duplicated markers|690 / 298 unchanged|681 / 30 unchanged|

Means weight species equally. Prior had 24,927 full and 22,002
representative matches. Higher F1, stable short hits and fewer
chimera flags support this default despite more partials. We kept
the fragment and competing-exit checks even though 48 losses remain.

## Which ends changed?

The [crowded-junction comparison](v3_fragment_recovery.md) counts
distinct eligible RNA sequences with any bi90 hit within each library. Identical
RNAs exchanging IDs do not change this count. Scoring still matches IDs
one-to-one. Of the 50 losses, 48 longer queries contained the entire
prior query on one strand. The larger overhang was on the annotated
3′ side for 43. None of the 50 selected current queries had a bilateral
hit to another eligible RNA. The two without exact containment may
also have changed internally.

In Salpingoeca, the only development library, 35 of 38 longer queries
aligned over ≥95% of their length to the genome at ≥95% identity. All
38 had ≥4 linking fragments at the nearest boundary between flanks of
span >k. This could reflect longer UTRs or read-through. Genome
continuity alone cannot establish an RNA end.

A depth-only screen would have shortened existing hits. The first assembly trial
with coding and fragment guards gained 14 matches but lost one covered RNA.
Cutting before an alternative could also leave a prefix that containment
removed. Protecting competing emitted exits kept that RNA. The revised
trial retained all 122 gains, recovered two losses and resolved 11 earlier
overhangs. All 13 shorter queries were embedded in current ones.
The table shows support at the actual cut. The audit measures the boundary
nearest the annotated end, which can differ. For XM_004990856.1 the latter
had 56 votes.

|Salpingoeca RNA|Current → candidate nt|Depth inside → outside|Edge observations|Linking fragments|
|---|---:|---:|---:|---:|
|XM_004990856.1|3,042 → 2,283|21.97 → 9.38|10|9|
|XM_004997931.1|3,239 → 2,236|24.44 → 155.36|10|10|

Of 57 new full-catalog sequence hits, 52 came from 22,828 earlier
overhangs (≥90% target coverage but no bilateral hit in either prior
or current). All 52 selected queries became shorter. **47** occurred
verbatim within the current query on one strand. The other five
could reflect a change of path or alignment. All 16 new losses had a
shorter, exactly embedded query covering <90% of the target.
Rice gained 27 sequences and lost 12.
Guillardia gained nine and lost one. Chlamydomonas lost three sequences
and two matches in each catalog.

## Default rule

After phasing and splice retries, check only initial paired eukaryotic
walks without long reads or `--keep-short-fragments`. Exclude bridges
and tandems. Use the longest complete ORF under the configured code
and starts if it beats the opposite strand. Scan inward from the
transcript's inferred 3′ end for the first boundary
meeting all of these conditions.

* Keep ≥600 nt and the configured minimum, at least half translated.
  Leave ≥1 mean read length beyond the stop and remove ≥2 read lengths.
* Require a twofold change in segment mass / span, rounding against
  a cut. Require inside span ≥2k and depth ≥8, outside span >k.
* Both adjusted observations at the inner edge and oriented fragment
  links must be ≤half the inside depth. Each fragment votes at most once
  per link. Veto degrees above eight, any other emitted exit or a rival
  with at least as many votes.

Re-spell and check depth before containment, grouping and quantification.
The rule misses ends inside segments and depends on a complete ORF.
`--keep-short-fragments` bypasses this check along with other paired
filters. `--no-orf-branches` alone leaves the check active.

## Measurement

The [table](evidence/v3_termination.tsv), [audit](evidence/v3_termination_audit.tsv)
and [manifest](evidence/v3_termination.json) use new runs. Prior disables
only crowded recovery. Current is the supplied 0.7.0 build (original commit
`6b43c5c72801c8a51a2bb805db26975c81e08632`). Both reproduced
archived FASTAs, maps, confidence, non-time reports and RNA PAF hashes.
We froze the rule and executable before the other seven libraries,
including rice and Chlamydomonas. These holdouts apply only to this study.
Afterward we moved one blank line in `paths.rs` to preserve the offline
probe patch. The rebuilt binary differed only in the Mach-O UUID and
signature. The manifest records both builds.

[Scoring](v3_redundancy.md#measurement) used minimap2 2.31-r1302 on
each catalog, 5M pairs (seed 20261221), four threads, automatic high
depth and fragment storage, quantification off. bi90 requires ≥100
aligned bases, ≥95% identity and ≥90% coverage both ways. bi95 raises
coverage to 95%. F1 (%) is 200 × matches / (records + eligible targets).
Short hits use RNAs <500 nt. Chimera flags are a proxy. The pristine
scorer used 125 eukaryota_odb12.2 markers, code 6 for Tetrahymena scoring
only. Complete includes duplicated.

The audit shows one alignment per build for inspection (most matches,
then query coverage). Left/right count unaligned bases of the current
query in FASTA orientation. Offsets locate the prior or candidate
query within current on either strand
(−1 for no exact containment). New losses show the best surviving alignment.

Warm assembly on a shared M2 Max (64 GiB, macOS 27.3.1) took 241.0 →
249.4 s total (+3.5%), with peak process RSS 1.606 → 1.611 GiB. Timings include
both catalogs, excluding scoring. Auto used disk. After initial runs
each pair ran back-to-back, candidate first at odd panel positions.
Repeats rechecked inputs and deterministic outputs. Transfers and
sampling could overlap. Changes ranged from −37.5% to +50.0%.
We repeated the five pairs differing by >20% of the faster time in
reverse order after the panel. Averaging warm runs within library gives 212.3 →
218.5 s total (+2.9%). In these five rechecks inference took 11.74 → 11.57 s,
graph construction 75.62 → 85.60 s. A private release build timed the
emitted-mask reset through `terminate` with `Instant` at 16.4 ms in
Tetrahymena and 11.3 ms in Dictyostelium, with identical deterministic
outputs. A small whole-run cost remains unresolved.

## Four-library follow-up

These [three Arabidopsis libraries and one fly library](evidence/recovery_inputs.tsv)
were outside the eight-species study. We used them to assess the regression
and develop one guard, so they cannot serve as fresh holdouts for it.
Hashes for both mates, cDNA, Salmon and eligible IDs matched for all
5,143,493 pairs.

The comparisons below use the original commit IDs. The history rewrite
preserved both Git trees (original commit → reachable commit).

* Current baseline `6b43c5c7` → `3fa14007`
* Termination candidate `df1f5ce2` → `79b557c8`

Values show **`6b43c5c7` → `df1f5ce2` → experimental guard**. We verified
the manifest's `base` source hash, then `post_freeze.source` after overlaying
only the four Rust files below. Each release build ran default `assemble` with
`--threads 4 --filtered --representatives --representative-map --report`
and local `--scratch-dir`. Each catalog used minimap2 2.31-r1302 with
`REFERENCE_ALIGNMENT_OPTIONS`, Salmon TPM ≥1, `one_to_one_recovery.py`
and `transcript_output.py`. Means weight libraries equally.

|Metric|Full|Representatives|
|---|---:|---:|
|SRR5285482 bi90|895 → 895 → 895|810 → 810 → 810|
|SRR11214545 bi90|1,275 → 1,276 → 1,275|1,142 → 1,143 → 1,142|
|SRR15294172 bi90|1,143 → 1,141 → 1,143|1,064 → 1,062 → 1,064|
|SRR27930027 bi90 (fly)|2,677 → 2,672 → 2,678|2,197 → 2,196 → 2,198|
|Total bi90 matches|5,990 → 5,984 → 5,991|5,213 → 5,211 → 5,214|
|Mean bi90 F1 (%)|8.7955 → 8.7856 → 8.7974|8.5634 → 8.5599 → 8.5655|
|Total bi95 matches|2,699 → 2,698 → 2,699|2,299 → 2,299 → 2,299|
|Partials|59,038 → 59,050 → 59,037|51,402 → 51,408 → 51,402|

We traced all 33 fly cuts before testing the guard. For FBtr0087782,
depth fell from 136.26 to 5.90, yet eight adjusted inner-edge observations
and 11 linking fragments supported continuation. Cutting removed 450 nt
and reduced target coverage from 1,443/1,474 to 994/1,474. We vetoed a
cut on a drop only when **both** counts reached the outer segment's mean
depth rounded up. References played no role in the decision.

The guard reversed 27 fly cuts and 42 of 53 overall. Longer queries
restored seven distinct full-catalog fly bi90 RNA hits and two in
Arabidopsis. One more apparent recovery (FBtr0307760) came from tied
alignments. Swapping just the IDs `tx1962` and `tx1963` in the fly
`df1f5ce2` FASTAs added one match at both thresholds in each catalog.
The table uses original IDs.

The same support pattern occurred at useful cuts. For FBtr0078730,
six observations and five fragments exceeded the outer depth of 4.69.
Keeping the long query here and at AT5G44650.1 undid both new
representative bi95 hits. Neither overhang had another eligible bi90
hit. Accounting for the tie, the guard lost one representative bi95
match overall. With the original IDs it gained seven full and three
representative bi90 matches, enough to warrant a paired replay.

## Frozen guard on the eight species

**We kept `df1f5ce2`.** The guard reduced partials but lost bi90 matches
in five species and gained none in the other three. The losses exceeded
the four-library gains in both catalogs.

We reran `df1f5ce2` and the same guard on the original 5M pairs per
species with the [measurement controls](#measurement) above. In
`terminal_shift`, let `d = ceil(outer mass / outer span)`. We vetoed a
cut only when `d` was at most half the inside depth and both adjusted
observations and linking fragments were ≥ `d`. Both builds reproduced
their catalogs, maps, confidence and non-time reports on repeat, including
reverse-order rechecks for Tetrahymena and Chlamydomonas. For all 16
`df1f5ce2` catalogs the FASTA, RNA and genome PAFs and marker files
matched the archive.
The seven species outside Salpingoeca were holdouts in the original study.
This replay reuses them for regression testing.

Each cell gives **guard minus `df1f5ce2`**, full / representative counts.

|Species (run)|bi90|bi95|Partials|Chimera flags|
|---|---:|---:|---:|---:|
|Rice (SRR12023559)|−6 / −6|−1 / −2|−15 / −10|0 / 0|
|Chlamydomonas (SRR8306012)|0 / 0|+1 / +1|0 / 0|0 / 0|
|Salpingoeca (SRR9945457)|−3 / −2|−1 / −1|−3 / −2|0 / 0|
|Tetrahymena (SRR26924267)|0 / 0|0 / 0|0 / 0|0 / 0|
|Dictyostelium (SRR31059543)|0 / 0|0 / 0|−1 / 0|0 / 0|
|Emiliania (SRR10584696)|−2 / −2|0 / 0|0 / 0|0 / 0|
|Guillardia (SRR6475615)|−4 / −3|−3 / −2|0 / 0|0 / 0|
|Naegleria (SRR32097004)|−1 / −1|0 / 0|−4 / −1|0 / 0|
|All eight|−16 / −14|−4 / −4|−23 / −13|0 / 0|
|Original seven holdouts|−13 / −12|−3 / −3|−20 / −11|0 / 0|

Full bi90 matches fell from 25,135 to 25,119 and representative matches
from 22,196 to 22,182. Mean bi90 F1 (%) fell from 11.7230 to 11.7155
and from 13.6805 to 13.6731, respectively. Mean bi95 F1 (%) also fell
from 6.7070 to 6.7049 and from 7.8685 to 7.8666. Counts of short hits,
complete markers and duplicated markers stayed the same.

The guard kept all 218 crowded-junction gains and both regained Salpingoeca
RNAs. It lost 25 of the 57 distinct full-catalog RNA hits added by
`df1f5ce2`, including 24 [earlier overhangs](evidence/v3_termination_audit.tsv).
It restored seven of the 16 losses, all in rice, where it also undid 15
gains. Support matching the lower depth can protect real 3′ UTRs, but it
also preserves overhangs that prevent bilateral recovery.

## Replay

Run at the Git repository root. Use the baseline tree for the build and
the candidate tree for `bench` and `docs`. Export tracked files into
private scratch outside any worktree. Build pristine and diagnostic
binaries first, then patch only the four Rust files listed below.
Use the [read-only Phase 1 access](v3_fragment_recovery.md#replication)
and a populated offline Cargo cache. Keep scratch below 48 GiB with
at least 18 GiB free. Run sequentially in private local scratch.
The measured study staged verified inputs in batches, scored the current
development catalog before freeze and ran the noisy-pair rechecks last.
Replay performs these checks per library. The tables go to `$work`.

```bash
set -euo pipefail
umask 077
tmp=$(mktemp -d)
tree="$tmp/source"
work="$tmp/work"
mkdir "$tree" "$work"
git archive 2a8b3faa9c0768a6d96e972c213a1ae8ff86f2f0 Cargo.toml Cargo.lock src crates tests | tar -xf - -C "$tree"
git archive 3ddda872e64dffdc320726966c1a81ab36086a5d bench docs | tar -xf - -C "$tree"
git diff 2a8b3faa9c0768a6d96e972c213a1ae8ff86f2f0 3ddda872e64dffdc320726966c1a81ab36086a5d -- \
  crates/mintx-v3/src/{paths,termination,tests}.rs tests/cli_v3.rs > "$tmp/change.patch"
cd "$tree"
export TMPDIR="$work" CARGO_TARGET_DIR="$work/tests" CARGO_BUILD_JOBS=4 RUST_TEST_THREADS=4
driver=bench/v3_termination.py
python3 -BS "$driver" base "$work"
git apply "$tmp/change.patch"
python3 -BS "$driver" freeze "$work"
(
  cd "$work"
  file=eukaryota_odb12.2.2026-05-13.tar.gz
  curl -q --limit-rate 19M -fsS "https://busco-data.s3.amazonaws.com/lineages/$file" -o "$file"
  curl -q --limit-rate 19M -fsSL https://codeload.github.com/lh3/minimap2/tar.gz/refs/tags/v2.31 -o mm.tar.gz
  shasum -a 256 -c - <<'HASHES'
6267f7b111fe7826e0d9f2a3dcd2e01d5b3bb0c6e54476e3d1b08dcba96424ce  eukaryota_odb12.2.2026-05-13.tar.gz
bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b  mm.tar.gz
HASHES
  tar -xzf mm.tar.gz
  make -C minimap2-2.31 -j4 aarch64=1
)
python3 -BS "$driver" init "$work"
python3 -BS "$driver" run "$work" SRR9945457 SRR26924267 SRR31059543 SRR10584696
python3 -BS "$driver" run "$work" SRR6475615 SRR32097004 SRR12023559 SRR8306012
python3 -BS "$driver" report "$work"
cargo fmt --all -- --check
cargo test --locked --offline --workspace --all-targets
python3 -BS -m unittest discover -s bench -p 'test_v3*.py'
```
