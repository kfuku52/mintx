# Should mintx v3 enable ORF extension or branching by default?

**Keep both options opt-in for bulk eukaryotic mRNA-seq.** On recovery
alone, using both flags gave the highest counts. It gained 44 matches
at 90% coverage (+0.40%) across 15 libraries, but only 14 at 95%. Pooled
90% F1 rose from 4.7396% to 4.7570% (+0.0174 percentage points). Four
libraries received extra records with no extra matches, and 20 previously
well-aligned outputs lost that status after extension. Only two libraries
gained low-expression matches. These data support offering both flags to
users prioritizing recovery. [Assembly cost](#assembly-cost) varied enough
across runs that a small, consistent slowdown cannot be estimated reliably.

## What was compared

The [60 measurements](evidence/v3_orf_default_comparison.tsv) cover the same
15 public paired-end bulk RNA-seq libraries as the
[outer-link evaluation](v3_orf_outer_links_2026-12-23.md). All four modes use
its **same post-change release binary**. The earlier comparison changed the
binary with both flags on. Here each library supplies its own unflagged control.

| Mode | Options added to `assemble` | Effect on the primary FASTA |
|---|---|---|
| default | none | Current eukaryotic defaults |
| extend | `--extend-orfs` | Can lengthen an existing record at one end |
| branch | `--orf-branches` | Can append candidate isoforms |
| both | `--extend-orfs --orf-branches` | Extends first, then tests branches |

The 11 *Arabidopsis thaliana* inputs contain 11,428,523 pairs and the four
*Drosophila melanogaster* inputs contain 4,333,266. Library sizes range from
500,000 to 1,570,385 pairs. These are the supplied subsets, with no new
subsampling. The units below are library–transcript pairs. The same reference
in different libraries contributes separately.

## Recovery across 234,507 expressed references

| Mode | Outputs | Matches 90 | Precision % | Recall % | F1 % | Δ F1 pp | Matches 95 | F1 at 95 % | Low 90 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| default | 233,339 | 11,087 | 4.7515 | 4.7278 | 4.7396 | — | 4,750 | 2.0306 | 230 |
| extend | 233,339 | 11,104 | 4.7587 | 4.7350 | 4.7469 | +0.0073 | 4,755 | 2.0327 | 230 |
| branch | 233,492 | 11,116 | 4.7608 | 4.7402 | 4.7504 | +0.0108 | 4,760 | 2.0342 | 233 |
| both | 233,481 | 11,131 | 4.7674 | 4.7466 | 4.7570 | +0.0174 | 4,764 | 2.0359 | 233 |

* **Extension** changed 154 records and gained 17 matches at 90% and five
  at 95%. F1 rose in seven libraries and tied in eight. Of the changed
  records, six gained and 20 lost an alignment covering ≥90% of the query
  against any catalogue transcript. Sixteen losses were in plants. Crossing
  that threshold can reflect an overextended end or missing annotation.
* **Branching** appended 153 records to default. Of those, 125 had ≥90%
  query coverage. The one-to-one gains were 29 at 90% and ten at 95%.
  F1 rose in seven libraries and fell in eight. In each decline the
  denominator increased while the match count stayed fixed.
* **Both** extended 154 records and appended 142. Relative to extension
  alone, branching then gained 27 matches at 90% and nine at 95%.
  Relative to branching alone, both recovered 15 and four more respectively
  with 11 fewer outputs. Adding the two separate gains would overstate the
  90% improvement by two. The 20 losses in query coverage persisted.
* **Low expression** accounted for 62,454 eligible references. Recall in
  this group rose from 0.3683% to 0.3731% with branching, alone or combined.
  SRR11214545 gained one match and SRR27930027 gained two. Extension alone
  left all 15 counts unchanged.

No library lost one-to-one matches at either cutoff or in the low group.
Across libraries, newly covered expressed reference IDs at 90% numbered
17, 29 and 44 for extend, branch and both respectively. At 95% the counts
were four, nine and 12. No previously covered reference ID was lost at either
cutoff. An extra query can resolve competition between already covered
targets, so these ID counts can differ from gains in matching size.

### Species and consistency

| Species | Mode | Matches 90 | Matches 95 | Low 90 | Precision % | Recall % | F1 % | F1 up / tied / down vs default |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Plant | default | 6,625 | 2,013 | 102 | 3.9901 | 3.4248 | 3.6859 | — |
| Plant | extend | 6,630 | 2,015 | 102 | 3.9932 | 3.4274 | 3.6887 | 4 / 7 / 0 |
| Plant | branch | 6,641 | 2,015 | 103 | 3.9973 | 3.4331 | 3.6937 | 5 / 0 / 6 |
| Plant | both | 6,646 | 2,017 | 103 | 4.0004 | 3.4357 | 3.6966 | 8 / 0 / 3 |
| Fly | default | 4,462 | 2,737 | 128 | 6.6295 | 10.8657 | 8.2348 | — |
| Fly | extend | 4,474 | 2,740 | 128 | 6.6474 | 10.8949 | 8.2569 | 3 / 1 / 0 |
| Fly | branch | 4,475 | 2,745 | 130 | 6.6441 | 10.8974 | 8.2551 | 2 / 0 / 2 |
| Fly | both | 4,485 | 2,747 | 130 | 6.6595 | 10.9217 | 8.2740 | 3 / 0 / 1 |

Plants contributed 193,442 eligible references (52,392 low), flies 41,065
(10,062 low). Both flags improved F1 in 11 libraries and slightly reduced it
in four. The median paired F1 change was +0.0104 pp, ranging from −0.00008
to +0.10981 pp. One fly library, SRR27930027, supplied 18 of the 44 extra
matches at 90% and eight of 14 at 95%. Excluding it leaves 26 extra matches
at 90% and +0.0108 pp pooled F1.

### Paired counts by library

Each cell gives **90% / 95% / low 90%** one-to-one matches. The last three
columns are changes from that row's default. Median gains at 90% were zero,
zero and two respectively. At 95% the median gain was zero for all modes.

| Library | Default | Δ extend | Δ branch | Δ both |
|---|---:|---:|---:|---:|
| SRR11214545 | 1271 / 394 / 45 | +1 / +1 / 0 | +6 / 0 / +1 | +7 / +1 / +1 |
| SRR27930027 | 2669 / 1648 / 120 | +8 / +2 / 0 | +12 / +7 / +2 | +18 / +8 / +2 |
| SRR5285482 | 895 / 280 / 12 | +1 / 0 / 0 | 0 / 0 / 0 | +1 / 0 / 0 |
| SRR15294172 | 1139 / 371 / 20 | 0 / 0 / 0 | +3 / +1 / 0 | +3 / +1 / 0 |
| SRR11541883 | 1170 / 739 / 3 | +2 / 0 / 0 | 0 / 0 / 0 | +2 / 0 / 0 |
| SRR5285888 | 430 / 127 / 1 | +2 / 0 / 0 | 0 / 0 / 0 | +2 / 0 / 0 |
| DRR016127 | 663 / 232 / 14 | 0 / 0 / 0 | +1 / 0 / 0 | +1 / 0 / 0 |
| SRR22878494 | 664 / 161 / 4 | +1 / +1 / 0 | 0 / 0 / 0 | +1 / +1 / 0 |
| ERR16803549 | 36 / 11 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| ERR16804251 | 21 / 6 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| SRR4733601 | 139 / 75 / 3 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| SRR12141748 | 1 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| SRR8270463 | 484 / 275 / 2 | +2 / +1 / 0 | +1 / +1 / 0 | +3 / +2 / 0 |
| SRR5304369 | 728 / 202 / 2 | 0 / 0 / 0 | +4 / +1 / 0 | +4 / +1 / 0 |
| SRR5262995 | 777 / 229 / 4 | 0 / 0 / 0 | +2 / 0 / 0 | +2 / 0 / 0 |

## Scoring and checks

* Use each library's supplied Salmon `quant.sf` unchanged. Eligible means
  TPM ≥ 1. The low group is 1 ≤ TPM < 5. All eligible IDs were present in the
  respective cDNA catalogue (TAIR10 or BDGP6.54).
* Map **every complete output FASTA** to its species index. Include both
  strands and secondary alignments with no MAPQ filter. Require at least
  100 alignment columns and ≥95% identity (PAF matches divided by block
  length). A single alignment must cover ≥90% of both query and target
  by coordinate span. Repeat with both cutoffs at 95%. Do not merge hits.
* Compute [maximum one-to-one matching](../bench/one_to_one_recovery.py)
  within each library for each threshold. Compute `low90` independently on
  the graph restricted to low targets. A competing higher-TPM isoform cannot
  consume a query in that calculation. The low count is not additive to
  `match90`.
* For matches M, all output records O and eligible references E, precision
  is M/O, recall M/E and F1 2M/(O+E). Pool counts before taking ratios.
  The TSV stores fractions. Tables use percentages and absolute differences
  in percentage points (pp). Unmatched outputs include partial transcripts
  and potentially valid sequences outside the expressed annotation.
* The TSV's `*_id_gain` and `*_id_loss` compare sets against default within
  each library. For `match90`, `match95` and `low90`, these are reference
  IDs with any qualifying edge, before assigning queries. This avoids
  counting arbitrary changes between tied maximum matchings. `query90`
  instead tracks output IDs with ≥90% query coverage against **any**
  catalogue transcript, keeping the block and identity filters but dropping
  the target coverage and expression requirements.

All 15 `both` FASTAs matched the
[prior candidate hashes](evidence/v3_orf_outer_links_2026-12-23.json)
under `other_bulk.samples.*.change.sha256["tx.fa"]`. All four SRR22878494
hashes also matched the prior candidate's `timing.sanity` records. The output counts,
90% matches and low matches also reproduced the prior per-library totals
(`before` plus `change`). On all 60 PAFs the existing evaluator independently
recomputed the same three matching sizes and reference ID counts. The
runner checked unique FASTA IDs, record counts and order. Extension retained
each original sequence as a prefix or suffix. Branching retained the
entire default FASTA byte for byte at the start of its output, and both
retained the entire extended FASTA in the same way.

### Limits of the decision

This is a reused panel of two species, with heterogeneous depths and some
related samples. These are descriptive paired differences. They cannot
establish performance on unseen taxa or full-depth libraries. Salmon
estimates, incomplete annotations, alternative isoforms and the secondary
alignment cap can all affect apparent matches. This evaluation does not
establish splice or end accuracy, rule out chimeras or measure the impact
on downstream abundance estimates. Independent deeper samples with
orthogonal validation of the changed ends and added isoforms would inform
a broader default decision.

## Assembly cost

Both flags took longer than default in 11 of 15 libraries. The median
paired difference was **+0.9% wall time**, with individual differences
from −5.0% to +6.4%. The corresponding medians for CPU time and peak RSS
were +0.3% and +0.1%. These describe this run on a shared machine.
Background activity and a single measured round on 13 libraries limit
how precisely we can attribute the differences to the flags.

Each library contributes once. The absolute columns give the median of
the 15 library values. For the change columns, first calculate
100 × (mode / default − 1) **within each library**, then report the
median and range in percent. Dividing the two panel medians can give
a different sign because the libraries can change rank.

| Mode | Wall s | Δ wall | CPU s | Δ CPU | Peak RSS MiB | Δ RSS |
|---|---:|---:|---:|---:|---:|---:|
| default | 4.73 | — | 11.60 | — | 609.7 | — |
| extend | 4.79 | +0.1% (−6.8 to +9.7) | 11.54 | +0.5% (−7.3 to +4.4) | 627.7 | +0.1% (−9.3 to +13.3) |
| branch | 4.69 | +0.3% (−7.9 to +9.0) | 11.42 | −0.4% (−7.8 to +3.6) | 582.6 | −1.1% (−13.8 to +7.5) |
| both | 4.68 | +0.9% (−5.0 to +6.4) | 11.49 | +0.3% (−6.2 to +3.9) | 643.2 | +0.1% (−9.7 to +13.9) |

SRR12141748 had the longest wall time and highest peak RSS in all four
modes (17.22–18.12 s and 1,544–1,710 MiB). On this single round, both
flags used 9.7% less peak memory than default. On SRR5285888 they used
13.9% more. Neither extreme was repeated.

### Four measured rounds per mode

Values are medians with the minimum and maximum in parentheses.

| Library | Mode | Wall s | CPU s | Peak RSS MiB |
|---|---|---:|---:|---:|
| SRR22878494 | default | 1.47 (1.44–1.53) | 3.41 (3.39–3.56) | 344.7 (342.7–349.2) |
| SRR22878494 | extend | 1.44 (1.41–1.60) | 3.36 (3.34–3.57) | 346.1 (331.3–347.2) |
| SRR22878494 | branch | 1.45 (1.41–1.54) | 3.39 (3.33–3.53) | 346.7 (343.7–348.8) |
| SRR22878494 | both | 1.48 (1.45–1.53) | 3.45 (3.39–3.53) | 343.9 (342.9–344.4) |
| SRR27930027 | default | 5.40 (5.37–5.42) | 14.21 (14.14–14.26) | 609.7 (606.4–612.4) |
| SRR27930027 | extend | 5.45 (5.43–5.53) | 14.38 (14.32–14.52) | 610.1 (606.4–610.7) |
| SRR27930027 | branch | 5.46 (5.36–5.57) | 14.31 (14.12–14.52) | 610.2 (608.2–612.4) |
| SRR27930027 | both | 5.50 (5.44–5.58) | 14.42 (14.28–14.55) | 613.8 (610.4–616.0) |

On the 500,000-pair plant library, all four wall-time ranges overlap.
Both flags finished sooner than default in two rounds and later in two.
On the million-pair fly library, extension alone and both flags took
more wall and CPU time than default in every round. The difference in
median wall time for both flags there was about 0.10 s. This suggests
a small cost on that input. The repeated runs do not establish a
general speed ranking or reliable memory savings.

### Timing protocol

The runner times only `assemble` with gzipped inputs, FASTA and report.
One species index is built per reference for the separate accuracy pass.
Indexing, alignment, matching, report parsing and hashing are outside the
timer. Wall time spans process launch through `wait4` on a monotonic clock.
CPU time is child user plus system time. Peak RSS comes from the same
`wait4` call (Darwin bytes divided by 2²⁰). All runs used four threads
on one machine. Assemblies ran serially, with unrelated background work
left running. No load threshold or outlier filter was applied.

The order default, extend, branch, both rotates left by the zero-based
library position and again by the round number. For SRR22878494 (500,000
pairs) and SRR27930027 (1,000,000 pairs), each mode gets a full unmeasured
warm-up and four measured runs, one at each position. Other libraries get
one full warm-up before a single measured round. Warm-ups use the preceding
rotation, taking its first mode for the single warm-up. The TSV gives
the median of each metric per library and mode, with individual measurements
in round order in `wall_s_runs`, `cpu_s_runs` and `rss_mib_runs`.
All 21 warm-ups and 84 timed assemblies reproduced the corresponding
scored FASTA SHA-256, output count, extension count and branch count.
The timing pass preserved all 60 sets of scores and input digests.

## Reproduction

Run from the project root with Python ≥3.10, the supplied `work/` tree and
the prior JSON. Both phases used arm64 Python 3.14.7 on an Apple M2 Max
(12 cores, 64 GiB) running macOS 27.0.1. The Python code uses the standard
library and local bench modules. To repeat just the assembly measurements
against the saved scores, write to a separate file as below. The tests
check the evidence in `docs/evidence/`.

```sh
result=$(mktemp "${TMPDIR:-/tmp}/mintx-orfs.XXXXXXXX")
python3 -B -S bench/orf_default_comparison.py \
  --time-only docs/evidence/v3_orf_default_comparison.tsv > "$result"
python3 -B -S -m unittest bench.test_orf_default_comparison
```

Omit `--time-only` and its argument to run both phases from scratch.
Use `--accuracy-only` instead to generate scores with empty resource fields.
[The runner](../bench/orf_default_comparison.py) reads the accessions, species
and depths in `other_bulk.samples` in JSON order. Its `libraries()` specifies
the exact 15 sets of files, ignoring other downloads and quantifications.
Before timing, `--time-only` checks every `inputs_sha256` against the
concatenated file bytes of gzipped R1, gzipped R2 and `quant.sf`, in order.
It also checks the 15 saved `both` hashes against the prior JSON.
`sha256` hashes the complete uncompressed output FASTA. Compare reruns by
sample and mode, excluding the three resource fields and their run lists.

```sh
mintx=work/outer-20261223/candidate
mm=work/v2-fuzzy-gap-ab/tools/minimap2-2.30/minimap2
"$mintx" assemble -1 "$R1" -2 "$R2" -t 4 $flags -o "$fa" --report "$report" --scratch-dir "$tmp"
"$mm" -t 4 -x asm5 -d "$index" "$reference"
"$mm" -t 4 -x asm5 -c --secondary=yes -N 20 "$index" "$fa" > "$paf"
```

| Supplied file | SHA-256 |
|---|---|
| mintx 0.3.11 release | `f1673952547a9e0ecf6e655681775aa1ad344d04c5ab9b66bc57c32d4c98bdb9` |
| minimap2 2.30-r1287 | `c37b80e3aeb47770d3e83896f8bc5be090610291da337d946f9564f7e4145335` |
| TAIR10 reference (.gz) | `4a4302c4d5320cd8c26437bbb307145de63d749585931a144c40f5ffe47cbfe8` |
| BDGP6.54 cDNA (.gz) | `9ddb50ca3eb4f8612b4402b7328ab3655ebf68164abb4604d6d00f3e127106d4` |
