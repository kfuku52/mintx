# Cycle 977: read-supported extension of recovered families

## Objective

Cycle 977 follows the undercovered represented-family recovery from Cycle 976.
It asks whether newly retained near-full paths can be extended after selection,
using only direct read and mate evidence, without relaxing candidate selection
or guessing transcript-terminal bases.

MinTx default remains the option-free recall-first
`degraded-recall-full-chase-noisy` profile. MinTx precise remains the separate
`--component-preset degraded-recall` profile. Swiss-Prot guidance is off.

## Diagnosis

The newly retained Arabidopsis `AT5G62260` family exposed a pipeline-ordering
gap. The normal final read-overhang pass ran before undercovered-family records
were appended, so these records could never use it. Replaying the existing
read-overhang logic on the longest newly recovered family record found a
133-base suffix chain over three scans. Every introduced k-mer passed the
existing count-at-least-two filter, and the resulting record remained exactly
contained in one truth transcript.

This did not justify filling the complete transcript terminal. The extended
1,820-base record is contained at positions 16 through 1,836 of the 1,839-base
truth, leaving 16 and 3 bases at the two ends. Both terminal 25-mers occur zero
times in the raw reads, and neither terminal has a next graph edge with count
one or greater. A graph completion would therefore invent sequence rather than
assemble observed evidence. Cycle 977 deliberately stops at the last supported
base and does not claim a strict-full gain.

## Implementation

After final undercovered-family candidate recovery and its family-scoped
cross-group rescue, MinTx now reuses the existing iterative read-overhang
extension for only:

- genes that activated undercovered-family recovery in the current run;
- the longest retained record in each such gene;
- records emitted by undercovered-family selection or its scoped cross-group
  rescue; and
- extensions that pass all existing read-overhang choice, mate, added-length,
  and solid-k-mer checks.

No candidate threshold was relaxed and no new user-facing option was added.
The FASTA header uses the dedicated marker
`component_spanning_final_undercovered_gene_family_read_overhang=1`. Eleven
dedicated stitch-summary fields report scans, eligibility, activation, added
bases, short-mate state, and long-chain state separately from the earlier
native-incumbent pass.

A unit test verifies that only the requested recovered gene and its longest
eligible record can be extended, while an unrelated recovered-looking record
and a normal incumbent remain unchanged. It also locks the dedicated FASTA
marker.

## Current performance

All rows below are current Cycle 977 results. Each case contains 50 truth
transcripts. Rates and coverage means are macro-averaged, counts are summed,
and the resource columns use the controlled common A1+Y1 workload where
reported.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 977 | common A1+Y1 | 0.140000 | 0.190000 | **0.790000** | **0.770000** | **0.811931** | **0.829463** | 192 | 101 | 10 | 0.052083 | 16 | **0.999848** | **0.924147** | **5.910** | **74.88** |
| 977 | core seeds 1-3 | 0.140000 | 0.183333 | 0.783333 | 0.756667 | 0.809119 | 0.820877 | 533 | 296 | 35 | 0.065666 | 49 | 0.999728 | 0.908683 | n/m | n/m |
| 977 | independent seeds 4-6 | 0.130000 | 0.173333 | 0.746667 | 0.730000 | 0.802721 | 0.812922 | 575 | 299 | 42 | 0.073043 | 54 | 0.999511 | 0.897479 | n/m | n/m |
| 977 | unseen seeds 7-9 | 0.116667 | 0.166667 | 0.760000 | 0.740000 | 0.808884 | 0.835290 | 581 | 301 | 49 | 0.084337 | 66 | 0.999163 | 0.911612 | n/m | n/m |
| 977 | **all 18** | **0.128889** | **0.174444** | **0.763333** | **0.742222** | **0.806908** | **0.823030** | 1,689 | 896 | 126 | **0.074600** | 169 | **0.999467** | **0.905925** | n/m | n/m |

Only core Arabidopsis seed 1 changes. One existing record gains 133 bases;
record and gene-group counts do not change. Exact, strict-full,
full+contained, 90% single-record, chimeric, and uncontained metrics are
unchanged. Both coverage means and k-mer recall improve, with no k-mer
precision loss. Unseen Arabidopsis seed 9 reaches the new eligibility check but
its proposed overhang fails the solid-k-mer trim, so its FASTA remains
byte-identical.

## Current tool comparison

This same-input common Arabidopsis seed-1 plus yeast seed-1 table combines the
fixed Cycle 977 MinTx default output with the established current precise and
external-tool runs.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 977 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.790000** | **0.770000** | **0.811931** | **0.829463** | 192 | 101 | 10 | 0.052083 | 16 | 0.999848 | 0.924147 | **5.910** | **74.88** |
| 977 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 977 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 977 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 977 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so its gene
group count is parser-derived rather than a biological gene-call count.

MinTx default leads the three external assemblers on full+contained recall,
90% single-record recall, both coverage means, k-mer precision, chimeric rate,
uncontained count, speed, and RAM. It remains 1.36x faster and uses 35% less
peak RAM than rnaSPAdes in these measurements. This is not across-the-board
SOTA: exact and strict-full recall tie Trinity, and MinTx k-mer recall remains
below all three external tools.

## Generalization, determinism, and resources

The fixed release binary completed all 18 Arabidopsis/yeast cases. Seventeen
FASTA files are byte-identical to the fixed predecessor; the sole changed
record is truth-contained and introduces no chimeric or uncontained record.

All ten broader holdouts are byte-identical no-ops: fresh Arabidopsis, fresh
yeast, human seeds 1 to 3, mouse seeds 1 to 3, and precise Arabidopsis and
yeast. The new extension activates zero times in every holdout.

Eight controlled common A1+Y1 measurements give a median paired wall time of
5.910 seconds and maximum peak RSS of 74.88 MB. All eight A1 FASTA files have
one SHA-256, and all eight Y1 FASTA files have one SHA-256.

## Verification

- all 18 panel cases completed and were truth-evaluated;
- all ten broader holdouts completed and are byte-identical no-ops;
- no record, gene-group, chimera, or uncontained count changed;
- full Rust tests: 455/455 passed;
- full discovered Python benchmark tests: 1,001/1,001 passed;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed.

Artifacts:

- `work/cycle944-generalization/cycle977-final/`
- `work/cycle944-generalization/cycle977-aggregate.tsv`
- `work/cycle944-generalization/cycle977-holdout/`
- `work/cycle944-generalization/cycle977-resource/`

## Decision and next boundary

Promote the family-scoped late read-overhang pass. It converts directly
observed terminal sequence into longer retained output without increasing
artifact counts or weakening any selector.

Do not fill the final A1 terminal bases from the current short-read graph: they
are unobserved. The next cycle should leave this evidence boundary and scan the
remaining strict-full deficits for records whose missing terminal interval is
actually present in a read, mate-phased carrier, or retained source path. That
offers a route to strict-full gains without turning terminal completion into
reference-like imputation.
