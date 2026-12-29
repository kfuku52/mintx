# Known-truth validation of MinTx short reads

This Python 3.11 stdlib benchmark measures schema 1 and the experimental
SNP-phased FASTA using nonfunctional random plant-like RNA. Expressed
frequencies cannot establish genomic ploidy or donor count. Sequence proxies
cannot prove biological switch rates.

## Run from the repository root

Use a trusted `PATH` with `python3.11`, `cargo` and the Rust toolchain,
and cached Cargo dependencies. Inspect results before exiting this shell.

```sh
set -eu
umask 077
py=$(command -v python3.11)
work=$(mktemp -d "${TMPDIR:-/tmp}/mintx-diversity.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
export TMPDIR="$work" CARGO_TARGET_DIR="$work/target"
cargo build --locked --offline --release -j 4
mintx="$CARGO_TARGET_DIR/release/mintx"
"$mintx" --help
"$mintx" assemble --help
"$py" -BS -m unittest discover -s bench -p 'test_*.py'
"$py" -BS bench/diversity_benchmark.py --mintx "$mintx" \
    --smoke --seeds 31,79 --output "$work/smoke"
```

Rust checks, full run and optional baseline comparison in that shell

```sh
cargo fmt --all -- --check
cargo test --locked --offline --workspace --all-targets -j 4
"$py" -BS -m bench.diversity_benchmark --mintx "$mintx" \
    --seeds 31,79 --output "$work/full"
"$py" -BS -m bench.diversity_benchmark --mintx "$mintx" --baseline "$mintx" \
    --candidate-arg=--correction=off --candidate-arg=--no-orf-branches \
    --smoke --output "$work/flags"
```

Use distinct seeds (default 31,79) and a **new** directory per run.
`manifest.json` marks completion. No network, install or aligner is needed.

An earlier clean 0.9.2 build, 61 Python tests and release smoke fit 600 s here.
Across 16 libraries including the repeated negative control, each catalog
had 447 outputs for 566 locus haplotypes. Primary/alternate one-to-one counts
were 12/12 exact, 181/183 near and 162/164 phase-near. We observed 226/220
incompatibilities over 3,878 common pairs and 6 dosage and 7 heterogeneity
abstentions. No effect size is required.

### Which products are compared

* Score both catalogs from one `assemble -1 ../r1.fq -2 ../r2.fq -t 1
  -o main.fa --no-default-outputs --profile-out raw.json --phased-out alt.fa`.
  Require ordered `txN.phased` IDs, equal lengths and fewer differences in
  the original orientation for changed records. A baseline uses plain
  assembly on the same files and thread count.
* Repeat `--candidate-arg` per token allowed by `diversity_runtime.check_extra`.
  Paths, threads, metadata and sampling stay under harness control.
* Diploid replays test plain, profile, phase and both with a recounted
  512-fragment cap. Check catalog bytes, uncapped reports and phase
  counters. Declared subset replays supply
  `--profile-individuals`, `--profile-ploidy` and `--profile-strand`. Only
  metadata and individual proxy may differ.
* In `src/phase/evidence.rs`, relaxing three independent starts and stops to
  two requires adequate clean fragments, callable sites, π, replicated SNPs
  and low error. Error also guards local support. Spectrum calls are descriptive.
  Graph phasing stays on. Only sequences, loci and read length enter scoring.
* Recount Phred+33 scores from the generated quality strings for both mates,
  including duplicates. Recount the limited JSON prefix from its first 512 FASTQ pairs.
  Exclude whole constant Q3 and Q30 reads from both means. Check
  `phred_expected_error` against all scored bases and
  `phred_expected_error_q20` against the count and mean for Q ≥20 alone.
  Neither expectation measures realized substitutions.
* For the full prefix, check the logged maximum of the retained mean
  (≥10,000 retained scores), half the mate disagreement rate and singleton
  disagreement (≥1,000 respective observations). The limited and phase-only
  replays must match the full counters and FASTA bytes. Older schema 1
  releases without the retained key use the original mean over all scored
  bases and its support for this check. A malformed value or inconsistent
  key presence across replays fails validation.

## Matched design and audit

Smoke uses 2,400 pairs and ten loci per condition (diploid, indistinguishable
pool, homozygote, triploid, higher error, skew, eight donors and adapter).
Full uses 38 conditions of 9,600 pairs on 40 loci, 80 for dilution. Four
targets have short and distant blocks. Streams keyed by seed, locus and
purpose share templates, budgets and relevant draws across controls. No
outcome-based filtering.

* Templates span 850–1,220 bases with variable GC and a random stop-free
  interval for ORF orientation. Nested SNP panels target 0, 0.002, 0.01 and
  0.02. A molecule samples one whole phased copy.
* Models include triploid, autotetraploid and hexaploid simplex, two
  tetraploid subgenomes with fixed and private SNPs, triallelic sites, mixed
  sixths and 2/4/8/16 diploid donors. Vary donor contribution, donor-specific
  expression and imbalance (8% minor, continuous, or locus-wise beta(8,8)
  for extra-binomial dispersion).
* One AB donor and equally pooled AA and BB donors independently generate
  identical FASTQs. Blind reports, phase counters and catalogs must agree.
  Within-donor heterozygosity and metadata applicability differ.
* Reads are inward PE75/100/150 with clipped Gaussian insert lengths,
  variable orientation and cycle- and mate-dependent Phred scores. Clean
  Q45 reads have no substitutions. Controls isolate 3′ bias, depth,
  expression, adapters, repeats, paralogs and an 81-base exon omission.
  Polymorphic isoforms share linked exons. The duplicate treatment replaces
  about a third of the dominant-expression control's pairs by exact copies
  within the same locus and homolog.

Regenerate a library by seed, case and size (omit `--smoke` for full).

```sh
"$py" -BS -m bench.diversity_reads --seed 31 --case diploid --smoke \
    --output "$work/audit"
```

Compare printed SHA-256 values with `truth.tsv`. Replay `origins.tsv` maps
shuffled pairs to `truth.fa` IDs, donor, homolog, molecule, interval,
orientation, errors and spikes. Indices are zero-based and intervals half-open.
Assembly sees only reads. The benchmark removes temporary reads and products.

## Reading the result

Join by `seed,case` then `model` or invocation `mode`. TSV uses CSV quoting
and JSON arrays/maps. Blank numbers are unavailable. Distinguish supported
zeros and false calls using denominators and missing reasons.

* `manifest.json` gives design, environment, hashes and row counts.
  `runs.tsv` has argv, hashes, warnings, wall/CPU seconds and child peak RSS
  in KiB (wait4). Count the joint cost in `assemblies.tsv` **once**.
  Cache and startup affect timings. Repeat on one machine for cost comparisons.
* `truth.tsv` holds library counts and targets, including `scored_bases`,
  `retained_scored_bases`, `phred_expectation` and `phred_expectation_q20`.
  `truth.fa.gz` stores each sequence once by SHA-256. `copies.tsv.gz` gives
  donor membership, weights, sampled counts, genes and groups.
  `sites.tsv.gz` lists every SNP (1-based),
  frequencies, within-donor variation, physical and first-copy votes,
  observed bases (`?` for disagreeing mates) and links to the preceding SNP.
* `metrics.tsv` binds the same 41 scored metrics to the 16 groups below with schema
  fields, truth, support and difference. `profile_summary.tsv` aggregates
  counts, abstentions and comparable differences across seeds. Ascertainment
  affects these differences. `evidence.tsv` preserves raw, window, thinning
  and catalog counts once per library. The retained mean is a consistency
  check only. The error contrast still compares the original mean over all
  scored bases with realized substitutions per biological read base.

| Group | Independent reference and contrast |
|---|---|
| Heterozygosity | Within-donor variable positions divided by donor bases. Compare the declared single individual, unknown and pooled nulls separately |
| Expressed π | Mean of 1 − Σ p² over all source positions including invariant bases, using expected RNA allele masses per locus. Balanced diploid SNPs contribute 0.5 each |
| Error | Realized substitutions per biological read base, empirical overlap disagreement and score expectation. Compare clean, ordinary and noisy |
| Local linkage | Distinct true 31-base haplotypes across interiors containing ≥2 SNPs with physical flank space, and fraction above two |
| Expression | Positive per-haplotype mean physical depth, nearest-rank p90/p10, flat versus wide |
| Coverage | Physical center-depth quantiles including unseen bases, and the depth ≥8 subset. Compare dilution and read lengths |
| Repeats | Canonical truth 25-mer positions repeated in one record, with an inserted repeat control |
| Sharing | Positions shared across distinct truth records, including alleles, isoforms and the planted paralogs |
| Splicing | Internal gaps among known related haplotype pairs, contrasted with equal-length paralogs and independent sources |
| Imbalance | Folded expected RNA frequencies and mean absolute distance from 0.5 at biallelic sites |
| Dosage | Multiallelic fraction of variable positions and known expressed modes. Absolute ploidy must remain null |
| Heterogeneity | True low-MAF tail among biallelic sites at physical depth ≥50 and spread of frequencies. Absolute pooling must remain null |
| Degradation | Mean fraction of terminal-quarter depth at the 3′ end across source loci with end coverage |
| Contamination | Planted terminal adapter fraction and actual motif hits, including accidental matches. No taxonomic purity test |
| Duplication | Ordered identical sequence pairs beyond the first per fragment, distinct from planted copy counts and abundance |
| Strand | Actual sense R1 fraction and per-locus absolute directional skew. ORF-based votes can be sparse or misoriented |

`depth.tsv` separates physical depths below 8, 8–19, 20–49 and ≥50. Count
a fragment center once if either mate spans 12 bases on both sides, before
error masking or hash thinning. Show biological and realized MAF histograms
(width 0.05, last bin includes 0.5), π and product supports separately.
Finite π uses Σ c(n−c)/(n(n−1)) for distinct fragment draws at depth ≥2.
The product instead samples exact local contexts and censors weak support.
Nearby variants split flanks, similar loci collapse, and depth, rare alleles,
duplication and sequencing noise bias the observed spectrum.

`spectrum.tsv` preserves both nullable calls, reasons and site counts.
`fits.tsv` shows depth ≥20 and ≥8 at rho 0 and 0.015, including unavailable
fits. `spectrum_summary.tsv` separates calls, abstentions and comparable
agreements by **true RNA shape**. Classify biallelic probabilities rounded
to nine decimals as 1/2, 1/3, 1/4, 1/6, quarters or sixths. Mixture weights
must be within 0.05 of equal site shares. A remaining distribution spanning
≥3 folded 0.1 bands with ≥10% below 0.2 is a broad-tail reference. Single
modes and the modeled dosage mixtures are narrow references. Other mixtures
and absent SNPs leave heterogeneity unclassified. These are descriptive
benchmarks for `dosage_pattern` and `heterogeneous_excess`, independent
of the fitted likelihoods. They do not identify biological contributors.

### Conditional RNA study

The [separate dosage assessment](diversity_dosage.md) compares a profiled
background and explicit alternative spectra with the original calls,
likelihood winners and free modes. It includes matched AB and AAB libraries,
indistinguishable controls, mixtures and 100,000-pair prefixes. We also
investigated linked evidence and diversity inside 31-base interiors.
That study added only the [conditional RNA comparison](profile.md#conditional-parental-contributions).
No changes were made to phasing or the 41 scored metrics.

The schema checks accept earlier profiles without `conditional_dosage`
and verify support, contrasts, frequency ranges, nulls and conflicts when
it is present. The larger study recounts the exact capped catalog prefix.
The original benchmark still requires the complete catalog to fit.

For regression, run the smoke and full commands above before and after
the change, keeping separate output directories. The smoke comparison
covered 16 libraries, 32 invocations and 3,878 primary adjacent comparisons.
The full comparison covered 76 libraries, 102 invocations and 84,739
comparisons. In each run 15 of the 19 result files were byte-identical,
including the full benchmark's 3,854 metric rows and 304 spectrum fits.
All primary and phased sequence hashes agreed. The four differing files
were `runs.tsv` (executable paths, resource use and new profile hashes),
`assemblies.tsv`, `contrasts.tsv.gz` and `paired_summary.tsv` (resource
use or its contrasts). No efficacy score changed. See the [paired byte
and cost check](profile.md#cost-and-equivalence-check-for-conditional-dosage).

### Nearby variation

The [fixed substitution layouts](diversity_nearby.md) separately test
the additive `evidence.nearby_variation` object against known diploid H
and RNA π. The schema checker accepts earlier profiles without the object.
When present it checks support, pair bounds, both rates and the two
nullable sums. The same smoke and full comparisons against the conditional
dosage build again matched 15 of 19 files, with only the same four files
differing for the reasons above.

## Assembly endpoints

`records.tsv.gz` gives output hashes, placements and counts.
`recovery.tsv.gz` includes every locus haplotype and its matches.
`phase.tsv` stores `mintx phase: ` stderr fields. `efficacy.tsv` tracks
fixed-coordinate changes and lost/gained evidence. `contrasts.tsv.gz`
compares treatments to controls, alternate to primary and both to baseline.
`paired_summary.tsv` gives support, missing pairs, directions and equal-seed
mean differences (right minus control).

* Use exact seeds on both strands and an ungapped offset against the union
  of known alleles. Require at least half the shorter sequence, at least 40
  aligned bases for normal records and ≤10% off-allele mismatches. Rank by
  overlap minus four times errors, then fewer errors. Flag a between-gene
  chimera if each side admits two disjoint gene-specific seeds from different
  genes. Ties and chimeras are unresolved for phase. Short or imperfect
  placements still contribute. Report unassigned outputs and aligned bases.
* Hold the primary placement fixed for alternate phase and base comparisons.
  Report Hamming errors against the closest whole haplotype and separately
  bases absent from every haplotype. At each variable site the call is the set
  of compatible haplotypes. Unknowns and third alleles break adjacent pairs.
  A switch proxy counts a disjoint pair of sets per callable adjacent pair.
  Distinguish distances ≤30, intermediate and ≥read length, and count all
  distant pairs separately. A mosaic has ≥2 called sites and empty global
  intersection, even if every adjacent pair is possible. Loss of evidence
  alone receives no repair credit.
* Test recovery independently on each catalog. Exact means full-string identity
  on either strand. Near requires ≥90% overlap of **both** lengths, ≥98%
  identity, no N and compatibility with one haplotype at **every**
  covered SNP in a best placement. Phase-near additionally needs ≥2 covered
  SNPs and an unambiguous target. Use maximum one-to-one matching, crediting
  identical sequences only once even on opposite strands. Precision includes
  all outputs. F1 is 2 × matches / (outputs + targets). Phase-near targets
  have ≥2 SNPs. In `assemblies.tsv`, `phase_near_recall` divides phase-near
  matches by `phase_targets`. The separate `phase_eligible_near_recall` uses
  ordinary near matches in that subgroup, including ambiguous recoveries.
  Report subgroup recovery for the four targets, low abundance
  (≤50 locus fragments), minor haplotypes (<20% RNA), repeats, paralogs and
  isoforms under the global matching.

Indels, very divergent sequences, unseeded regions, recent duplications and
ambiguous joins can defeat these ungapped proxies. A compatible overlap may
omit discriminating ends. Sites, isoforms and windows are correlated. The
negative pair repeats the same observations. No accuracy or improvement
threshold is used to choose samples.

## Independent parental markers

Use an existing primary assembly genome alignment made with minimap2
`--cs=short`. No alignment process runs here.

```sh
"$py" -BS bench/diversity_markers.py --syri parents.out.gz --paf primary.paf
"$py" -BS -m bench.diversity_markers --markers parents.tsv --paf primary.paf.gz \
    --assembly main.fa --changed alt.fa
```

Plain or gzip inputs. Skip blank lines and `#` comments. Use distinct A/C/G/T
bases, genome reference first. Chr1–Chr5 alias 1–5. Invalid SNPs stop both
modes with a line number. Report and drop all duplicate eligible sites.

* TSV uses `chrom pos ref alt` (tabs, optional header, 1-based), e.g.
  `1<TAB>6059<TAB>T<TAB>C`.
* SyRI accepts 11 fields plus optional annotation (SNPs use `-`).
  Tabs preserve empty fields. Space-only exports may use runs of spaces.
  Column 9 must name the type in 11 plus a numeric ID, e.g. `SNP2` for
  `SNP`. Only recognized events in `diversity_snps.EVENTS` can pass.
  Validate both single-base intervals (1–3 and 6–8, positive decimal
  coordinates), alleles (4/5) and parent region or alignment ID (10)
  before selecting parents beginning `SYN`. Convert other dialects to TSV.

Require one primary `tp:A:P`, MAPQ 30–254, ≥98%
matches per alignment block and ≥95% query coverage. Project forward
reference order through matches, substitutions, insertions, deletions, splice
skips and oriented clipped queries. Unaligned and deleted sites do not vote.

JSON includes covered loci, 10 kb bins, parental, third and unknown counts,
zero/single/multiple-call records, mixed records per informative record and
disagreement among successive parental calls ignoring other bases. A supported
pair requires two consecutive agreeing calls per side. Also count mixed
records with ≥2 calls per parent. Paired mode checks matching FASTA IDs and
lengths after optional terminal `.phased` normalization. Every PAF query ID
and length must match the original FASTA, including explicit `--paf-no-hit`
rows. Those rows contribute no alignments or calls. Paired mode checks
original projected bases and holds alignments fixed. Compare consecutive projected
sites callable in both, separating lost/gained pairs and zero information.
Unique gains/losses use (chromosome, position, parent) across all records.
Original alignment selection, reference error and mapping ambiguity remain.

## Optional fixed-policy controls

```sh
"$py" -BS -m bench.diversity_ablation --output "$work/controls"
"$py" -BS -m bench.diversity_benchmark --mintx "$work/controls/mintx-A" \
    --seeds 31,79 --output "$work/fixed3"
```

Repeat for B, C and the original in fresh directories. Match seeds, input
and primary hashes and flags. Compare adaptive to A (three starts), A to
B (two) and A to C (three, policy error zero, observed proxy still logged).
The utility accepts only the five source snapshots pinned in
`bench/diversity_ablation.py` (original, accelerated phasing, Q20,
conditional dosage and nearby variation).
The Q20 snapshot has SHA-256
`3e998f9b724e969297845d960ebfba081f38fd16e3edd853bcf3869bb2435e4b`.
The conditional dosage snapshot has SHA-256
`cfcc403c2b48a2e16751dca1b29f62ca2e2c63430b35e8a800d0b230955975ce`.
Independent file enumeration and SHA-256 checks covered all 141 inputs
of the conditional dosage snapshot.
Only `src/profile.rs`, `src/profile/spectrum.rs` and the two new Rust files
below differ from the Q20 inventory. The policy source is unchanged.
The [nearby variation](diversity_nearby.md) snapshot has SHA-256
`0c97a621e2220782f9d252ee9a96743da2af9c7ca6a7c156018c7d028d23adad`.
Its 143 inputs differ from conditional dosage only in `src/profile.rs`,
`src/profile/windows.rs`, `src/profile/tests.rs` and the two added Rust files.
Each pin covers `Cargo.toml`, `Cargo.lock`, `src/` and `crates/` in full.
The utility rejects drift and symlinks, changes only `Policy::from_raw` and verifies each copy
before and after compilation. The manifest records the actual snapshot.
Unknown input inventories fail before compilation, even if the policy is unchanged.
Each `cargo build --locked --offline --release -j 4` has private targets,
home and Cargo home, sharing only the local registry index and archives.
Ancestor or build directory `.cargo/config` or `.cargo/config.toml` stops
the build. Only binaries and a command/digest manifest remain. Tests always
exercise a fixed small fixture. They also check the current tree with a mock
build if attested, or require refusal before any build or output otherwise.
Tests and smoke never compile these controls.

All three offline builds completed for both conditional dosage and nearby variation.
The full 31,79 runs matched the adaptive input, primary and profile hashes
for all 102 invocation rows per build, including rows with no profile.
Each of the 76 phase rows per build used the requested minimum starts
(A 3, B 2, C 3). The controls deliberately use different phase policies.

## Local sources and complete new-file inventory

The Q20 trial adds no new files.

The conditional study adds exactly these five files.

| New file | Responsibility |
|---|---|
| `src/profile/conditional.rs` | Profile likelihood contrasts, support and abstention |
| `src/profile/conditional_tests.rs` | Numerical checks and confounded spectra |
| `bench/diversity_dosage.py` | Matched populations, compressed CLI trials and scoring |
| `bench/test_diversity_dosage.py` | Truth, compatibility, accounting and rejection checks |
| `docs/diversity_dosage.md` | Experimental design, commands, results and limitations |

The nearby variation study adds five files.

| New file | Responsibility |
|---|---|
| `src/profile/nearby.rs` | Central positions, pair differences and supplemental sums |
| `src/profile/nearby_tests.rs` | Nucleotide oracle, replication, support and limits |
| `bench/diversity_nearby.py` | Fixed layouts, blind and declared replays, paired errors |
| `bench/test_diversity_nearby.py` | Layout, schema, missingness and output checks |
| `docs/diversity_nearby.md` | Reproduction, held-out results and limitations |

Mode definitions and thresholds come from [the guide](guide.md),
[profile schema](profile.md), [phasing](phasing.md) and [v3](v3.md).
Relevant code includes `src/assembler.rs`, `src/profile.rs`,
`src/profile/{raw,metrics,windows,catalog,spectrum}.rs`, `src/phase.rs`,
`src/phase/{evidence,anchors,solve,protect}.rs` and
`crates/mintx-v3/src/paths/phase.rs`. Related checks are
`tests/cli_profile.rs`, `tests/cli_phase.rs`, `src/profile/spectrum_tests.rs`
and `bench/one_to_one_recovery.py`. Real-data inputs follow SyRI .out and
minimap2 PAF short cs conventions. Record their producing versions separately.

| New file | Responsibility |
|---|---|
| `bench/diversity_benchmark.py` | CLI, matched run plan, completion checks |
| `bench/diversity_panel.py` | Conditions, populations, expression |
| `bench/diversity_reads.py` | PE generation and single-library audit |
| `bench/diversity_observations.py` | Physical fragment counts |
| `bench/diversity_truth.py` | Independent numerical references |
| `bench/diversity_runtime.py` | Process costs and replay contracts |
| `bench/diversity_profile.py` | Nullable schema and metric bindings |
| `bench/diversity_alignment.py` | Localization and split-gene screen |
| `bench/diversity_score.py` | Recovery, matching and phase consistency |
| `bench/diversity_reports.py` | Per-sample evidence and outcomes |
| `bench/diversity_contrasts.py` | Paired and grouped summaries |
| `bench/diversity_io.py` | FASTA, hashes and strict tables |
| `bench/diversity_snps.py` | SyRI and TSV validation and indexing |
| `bench/diversity_paf.py` | PAF filtering and cs projection |
| `bench/diversity_markers.py` | Independent marker CLI and trajectories |
| `bench/diversity_ablation.py` | Optional pinned counterfactual builds |
| `bench/test_diversity_benchmark.py` | CLI, schema and accounting tests |
| `bench/test_diversity_panel.py` | Matched simulation and truth tests |
| `bench/test_diversity_score.py` | Hand-built assembly tests |
| `bench/test_diversity_markers.py` | SyRI, PAF and trajectory tests |
| `bench/test_diversity_snps.py` | Marker grammar and corruption tests |
| `bench/test_diversity_ablation.py` | Closed-source transformation tests |
| `docs/diversity_benchmark.md` | This guide |
