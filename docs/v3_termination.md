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
only crowded recovery. Current is the supplied 0.7.0 build. Both reproduced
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

## Replay

Run at the Git repository root with `HEAD` at the revision containing
this change, or set `change` to that revision. Export tracked files
into private scratch outside any worktree. Build pristine and diagnostic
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
base=6b43c5c72801c8a51a2bb805db26975c81e08632
change=${change:-HEAD}
tmp=$(mktemp -d)
tree="$tmp/source"
work="$tmp/work"
mkdir "$tree" "$work"
git archive "$base" Cargo.toml Cargo.lock src crates tests | tar -xf - -C "$tree"
git archive "$change" bench docs | tar -xf - -C "$tree"
git diff "$base" "$change" -- crates/mintx-v3/src/{paths,termination,tests}.rs tests/cli_v3.rs > "$tmp/change.patch"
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
