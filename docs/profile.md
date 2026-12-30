# Short-read profile, schema 1

MinTx can write an experimental JSON diagnostic for one bulk RNA library.
The main use case is inward-facing paired-end plant RNA-seq. The diversity
measurements describe **expressed sequence in a prefix of the library**.
Genome-wide diversity, DNA genotypes, the number of chromosome sets and the
number of contributors cannot be recovered from these measurements alone.
See the [biological comparisons, simulations and costs](diversity_validation.md)
from the development build.

## Request a report

Supply `--profile-out FILE` to either command. For example, for a known
single donor with known diploid somatic tissue, run

```sh
mintx assemble -1 leaf_R1.fq.gz -2 leaf_R2.fq.gz -t 2 -o leaf.fa \
  --profile-out leaf.profile.json --profile-individuals 1 --profile-ploidy 2
```

For an [offline sample](sample.md) with unknown contributors, run

```sh
mintx sample --manifest leaf.json --organism eukaryote --genetic-code 1 \
  -t 2 -o leaf --profile-out leaf.raw.json.gz
```

* `--profile-max-fragments N` sets a smaller prefix, from 1 through 100000.
  The default is 100000. This limit only affects the diagnostic.
* `--profile-individuals N` records the positive number of contributing
  individuals. A single library, sample, run or accession does not imply one
  individual. Supply `--profile-ploidy N` only for a known common somatic
  ploidy. `--profile-strand sense|antisense|unstranded` records the known
  orientation of R1 or the SE read relative to the RNA.
* Omit unknown metadata. The `supplied` object records these three values and
  the paired layout, using null for unknowns. Only the applicability of the
  individual heterozygosity proxy depends on contributor and ploidy metadata.
  The measured spectrum, depth, expression and direction votes are unchanged.
  The profiler never parses sample names, accessions, transcript labels,
  read IDs or file names for biological truth. Normal format detection, mate
  validation and the sample workflow's run order still apply.

All profile options require `--profile-out`. The separate
[`--phased-out FASTA` experiment](phasing.md) can use the same raw measurements
without requesting a report. With neither option there is no extra pass,
sidecar or plan field. A request never enables quantification,
representative selection, correction, annotation or a different assembly
setting. `--no-default-outputs` still allows the explicit profile.

## Inputs, outputs and resume

* `assemble` reopens regular short-read FASTA or FASTQ files, including
  compressed files, or resolved SRA/SRA Lite with the usual VDB requirements.
  Use matched `-1` and `-2` files or `--interleaved -i` for pairs. Single-end
  data contribute singletons. Both optional analyses exclude short-read
  stdin, pipes and BAM, since replay must be possible and BAM collation can
  require the whole file. Usual input and mate-ID checks apply. The replay
  also checks explicit FASTQ mate labels when present.
* `sample` retains its [manifest and local input rules](sample.md#input-requirements).
  It profiles the short runs in the workflow's sorted order, preserving
  fragment boundaries within each run. A hybrid run uses the short library
  and the hybrid primary FASTA. Neither command accepts a profile request
  for a long-only library.
* Choose a separate, regular output file. `-` is invalid. The file's own
  `.gz` suffix selects gzip, independently of the other output settings.
  `assemble` applies its normal [output checks](guide.md#outputs), including
  input aliases, explicit and inferred outputs and run caches. It can replace
  an explicitly named regular file. Each report is staged and published
  atomically. A late replay or write error can leave finished assembly files
  in place and returns failure.
* For `sample` use a new path under an existing parent **outside** the
  sample directory. The checked inputs, absent reserved files and lineage
  are protected too. The profile is external to `run.json`, `summary.json`
  and the sealed stages. Add, omit or change profile options on `--resume`
  without changing the underlying sample parameters. MinTx recomputes
  the report, checks the sample and publishes only after successful sample
  validation. A regular report already present on resume must match the
  recomputed JSON byte for byte after decompression. A mismatch fails and
  preserves the existing file. Use a fresh external path for a new profile.
  An interrupted or failed diagnostic can be retried on a completed sample.
  Reports from earlier schema 1 builds can lack `evidence.spectrum_fit`,
  `metrics.phred_expected_error_q20`, `evidence.conditional_dosage` or
  `evidence.nearby_variation`. Each addition changes the JSON bytes even
  on abstention. Choose a fresh external `--profile-out` path on `sample`
  resume across these builds. The saved sample needs no migration.
* Keep data immutable during the run. The profile requires a successful
  underlying workflow. An empty `assemble` catalog can still give read
  measurements. The usual `sample` requirement for a nonempty assembly
  and retained reads in each short run remains in effect.

## Cost and sampling

There is one extra serial replay of the raw short-read prefix and one scan
of a bounded prefix of the full primary FASTA. No corrected, clipped, merged
or reconstructed bases enter the diversity calculations. The `sample` replay
includes raw fragments subsequently dropped by trimming. `assemble` observes
its effective assembly read or base limit, including any override. Quantification
limits have no effect.

| Object | Hard limit in schema 1 |
|---|---|
| Raw prefix | 100000 fragments and 30000000 bases across both ends and all short runs |
| One short read | 1024 bases. An oversized mate excludes the whole fragment from measurements and consumes prefix budget |
| Primary catalog prefix | 4096 complete records and 1000000 bases |
| Retained site observations | 1048576 |
| Retained local haplotype observations | 262144 |
| Retained catalog positions | 131072 |

Stop at a prefix cap or before the first fragment or transcript that would
exceed the base limit. A cap indicator can be true at exact EOF. Standard
decoders can read ahead and materialize one complete record or pair to check
its size. The limits bound the analysis tables and work on accepted records.
They exclude decoder buffers, that lookahead and the underlying workflow.
The existing cooperative `--max-memory` checks also run during profiling.

Each of the last three tables starts with all keys. On overflow, increase
the required number of trailing zero bits in a fixed SplitMix64 finalizer
of the encoded key plus one, discarding observations that fail the new
threshold. Apply the same threshold to future observations. All observations
of a retained key survive together. The key is independent of the interior
allele. `hash_bits` gives the final threshold, with nominal key fraction
`2^(-hash_bits)`. A frequent key can drive further thinning. There is no
rescaling of counts to the full library. Sorted keys fix the summation order.
With the same inputs, order, options and build, there are no random seeds,
timestamps, identifiers or paths in the report.

Prefix sampling can overrepresent a lane, an abundant transcript or one
part of a catalog. A change in run order, available evidence or the hash
threshold can change the sample. Compare denominators as well as values.

## Reading the JSON

Check `kind == "mintx.short_read_profile"` and `schema == 1`. The document
also gives `mintx_version`, `supplied`, `sampling`, `evidence` and `metrics`.
`evidence.reads` records fragment and base totals, pairs, quality availability,
masked bases and prefix caps. Subtract pairs from fragments for singleton
counts. `evidence.sites.windows` and `evidence.phase.windows` account for
sampled contexts, repeat exclusions, sparse and rejected groups, callable
groups and retained support. `evidence.catalog` gives the index limits,
effective genetic code and position, target and fragment counts.

Each entry under `metrics` has the following fields.

| Field | Meaning |
|---|---|
| `value`, `unit` | Finite estimate and unit. Fractions use 0–1. A JSON null has no numerical meaning |
| `scope` | Population or measurement stage to which the estimate applies |
| `denominator`, `denominator_unit` | Number and type of contributing evidence units, including for means and percentiles |
| `numerator` | Event count for a count fraction, otherwise null |
| `missing_reason` | Null for a value, otherwise a reason such as `no_callable_contexts` or `pooled_individuals` |
| `uncertainty` | `no_evidence` for no support, `unidentified` for an unavailable estimate with support, `limited_support` for a value based on fewer than 30 units, otherwise `descriptive_only` |

The 30-unit flag is a small-denominator warning. It conveys no calibrated
confidence. Overlapping windows, repeated molecules and loci from one gene
are correlated. Many sampled bases can come from very few fragments or targets.
Use the quality counts, duplicate and multiple-template fractions, depth
strata, MAF histogram and pre-filter π to assess sensitivity. Percentiles
use the nearest rank. A zero with a positive denominator is an observed zero.
No usable windows, no biallelic sites or no oriented fragments instead give
nulls for the affected estimates.

## Read evidence

MinTx hashes the length-framed ordered sequences of each eligible fragment
before quality masking. `duplicate_fragment_fraction` is the excess copies
beyond the first divided by eligible fragments. Sharing only one mate does
not make a duplicate. Matching sequences can reflect high expression, PCR
or limited insert diversity. Without molecular identifiers, repeated
fragments retain their votes.

`adapter_contamination_fraction` counts fragments with either standard
sample adapter motif in either raw end, once per fragment. This includes
exact terminal 10–12 base prefixes of the 13-base motifs. In `sample`,
`sample_screen_flagged_fraction` additionally reuses the full product screen
for adapters or at least three distinct exact contaminant-panel 21-mers.
`sample_control_21mers` records panel size, zero for adapter-only screening
and null outside `sample`. These screens can match native sequences and
provide no estimate of taxonomic purity.

* `phred_expected_error` averages `10^(-Q/10)` over **all scored bases**
  before masking. Decode Phred+33 as `Q = byte − 33`. Mask scores below
  Q20 for window and anchor matches. FASTA and declared SRA Lite contribute
  sequence without quality evidence. Individually constant Q3 or Q30 reads
  might carry per-read scores. Count them as unscored, mask the entire Q3
  sequence and retain Q30 sequence. This per-read policy is independent of
  the sample trimming policy.
* `phred_expected_error_q20` uses the same score counts `n_Q` with Q ≥20
  only. Its value is `Σ n_Q 10^(-Q/10) / Σ n_Q` over those buckets, bounded
  above by 0.01 even after rounding. The denominator is
  `scored_bases − low_quality_bases` in `retained_scored_bases`. With none,
  the value is null with `no_retained_base_qualities` and `no_evidence`,
  even if the original mean exists. Positive counts below 30 give
  `limited_support`, otherwise `descriptive_only`.
  Both means use `errors_per_base` in `raw_short_read_prefix`, with a null
  numerator. They count scored positions on both ends of eligible fragments,
  including overlaps and duplicates, independently of placement or callability.
  They describe the supplied scores and cannot establish actual error rates.
  Of the two means, only the retained one enters
  [phasing](phasing.md#evidence-and-choices), with a separate minimum of
  10,000 retained scores.
* `mate_center_disagreement` compares opposite-strand mate observations
  with matching flanks before site thinning. `mate_error_proxy` is half
  that fraction, a first-order per-base proxy for rare independent errors
  with comparable rates on both ends. Disagreements contribute no site vote.
  Repeats can inflate this measure. Matching flanks, masking and shared
  errors can depress it. Nonoverlapping pairs may supply no comparisons.
* `singleton_disagreement` counts one discordant center at sites where all
  other votes agree, divided by all nonrepeated center observations in
  groups with depth at least eight before the support filter. Rare biological
  alleles can contribute. None of the error metrics is a truth label.

## Expressed variation and local phase

A site key consists of **two exact 12-base flanks** around one base.
Canonicalize the joined flanks against their reverse complement and orient
the center accordingly. Require an unmasked A/C/G/T window, a strand-resolvable
key and at least six changes between neighboring bases of the joined flanks.
An observation on just one mate is sufficient. Agreeing opposite mates count
once. A key occurring twice in one mate or in inconsistent mate orientation
is excluded throughout the sampled prefix. These are local sequence contexts.
Shared exons and similar gene copies can collapse together, while a nearby
variant, error or splice boundary can split one biological site into several
contexts or remove it from the callable set.

Retain alleles supported by at least three fragments and at least 5% of the
observed fragment depth. Require at least eight retained votes and reject
a context if discarded votes exceed the larger of one and 10% of observed
depth rounded down. These prototype thresholds suppress some errors and
also censor low-expression, rare or imbalanced alleles. Systematic errors,
RNA editing and duplicated templates can survive.

| Metrics | Definition |
|---|---|
| `coverage_p10`, `coverage_median`, `coverage_p90` | Fragment depths across observed nonrepeated contexts before the support filter, including singletons. No unseen sites are imputed |
| `callable_fraction`, `callable_coverage_p10`, `callable_coverage_median`, `callable_coverage_p90` | Fraction of those contexts passing filters, then retained depths among passing contexts |
| `snp_density` | Callable contexts with at least two retained alleles per 1000 callable contexts |
| `biallelic_site_fraction` | Exactly two supported alleles divided by all callable contexts, also available for unknown or pooled material |
| `expressed_heterozygosity_proxy` | Same biallelic fraction only for a supplied single individual without declared haploidy. It cannot assign variants to homologs, and can undercount multiallelic polyploids |
| `biallelic_multiple_template_fraction` | Fraction of biallelic contexts with at least two first-copy fragment votes for **each** allele. A masked first copy may reduce support. Different fragment strings need not be independent molecules |
| `maf_p10`, `maf_median`, `maf_p90` | Minor fragment count divided by retained depth for each biallelic context, then percentiles across contexts |
| `allelic_imbalance` | Mean absolute deviation of biallelic RNA allele frequency from one half. Sampling noise, allele-specific expression (ASE), dosage and differentially expressed paralogs all contribute |

For retained counts `c_i` and their sum `n` at one site, compute
`sum_i c_i (n - c_i) / (n (n - 1))`. This is the probability that two
distinct fragment votes differ. **`expressed_pi` averages this quantity
equally over all callable contexts, including monomorphic contexts with
zero differences.** For example, counts 4 and 4 at one site give 4/7.
Adding a callable invariant site gives π of 2/7. This is RNA-weighted
within a context. Unequal transcript coverage affects callability.
`expressed_pi_before_support_filter` uses the same callable contexts and
all their center votes before discarding weak alleles. The three
`expressed_pi_depth_8_19`, `expressed_pi_depth_20_49` and
`expressed_pi_depth_ge_50` values use retained depth.

`evidence.sites` records the monomorphic, biallelic and multiallelic counts.
The rows of `maf_histogram_by_depth` and entries of `callable_by_depth`
follow those three depth bands. Ten MAF bins start at zero with width 0.05,
include the lower edge and exclude the upper edge except for 0.5 in the
last bin. `minor_and_total_fragment_counts_first_64` gives up to 64 exact
`[minor, total]` counts in key order for inspection.

For local phase, use two 12-base flanks around a **31-base interior**.
Apply the same orientation, fragment, support and depth rules to intact
interior strings observed on individual reads. Require at least two variable
positions among supported strings. `local_phased_haplotypes` is their mean
number of distinct strings per informative window. `phased_more_than_two_fraction`
counts windows with over two such strings. There is no phase across an
unsequenced insert gap, no stitching across windows and no chromosome-scale
phasing. Many overlapping windows can describe the same event.

[`evidence.nearby_variation`](diversity_nearby.md) counts nearby substitutions
in the central seven bases of these interiors. Its two supplemental sums
combine different callable sets. They leave the original metrics, individual
proxy and phasing unchanged. See the linked validation for the limits of
interpretation, including false signals from paralogs.

`ploidy_multiallelic_fraction` is the fraction of polymorphic contexts
with at least three supported bases. `pooling_low_maf_fraction` is the
fraction of biallelic contexts at retained depth ≥50 with MAF below 0.20.
Inspect both alongside the full spectrum and phased counts. A single
frequency peak, extra haplotypes or a low-frequency tail cannot distinguish
ploidy, pooling, ASE, errors, paralogs and homeologs. `inferred_ploidy` and
`inferred_pooling` therefore remain null even with supplied metadata.

### Relative dosage and mixture evidence

Schema 1 adds `evidence.spectrum_fit`. It compares RNA count shapes. A
half-frequency peak also fits some quarter and sixth dosages. Identical
data from different donors give identical evidence. The fit neither
changes the absolute nulls nor guides assembly.

* Require ≥2 first-copy fragments per allele in each biallelic context.
  `fits` needs 24 contexts with retained depth ≥20 and `all_depth_fits` needs
  24 at ≥8. Otherwise that array is empty. Each uses binomial counts and a
  beta-binomial sensitivity fit with correlation 0.015 (beta concentration
  `1/rho - 1`). Condition on `c ≤ X ≤ n − c` for retained depth `n` and
  `c = max(3, ceil(observed depth / 20))`. Add the two masses for each
  minor count, counting ties once. Template, flank, coverage and expression
  biases remain. Linked windows are correlated.
* Compare 1/2, 1/3, 1/4, 1/6 and equal mixtures among retained sites for
  quarters (1/4, 1/2) and sixths (1/6, 1/3, 1/2). A free mode also tries
  0.05–0.50 by 0.01 for skew. Mix each with 2% diffuse mass (uniform
  unfolded counts) for outliers. The heterogeneous model tries 25%, 50%,
  75% and 100% diffuse instead. Its gain is the difference from the best
  ordinary mean log likelihood in nats per context.
* Require ≥0.03 nats per context and ≥3 total in both depth sets and both
  fits. For `dosage_pattern`, the same winner must beat other dosages and
  pure diffuse, without losing by this margin to skew or heterogeneity.
  These are descriptive margins. Null calls include abstention reasons.
* `heterogeneous_excess` requires a consistent win, ≥2 main-fit contexts
  in each of ≥3 folded MAF bands of width 0.1 and corroboration. Require
  ≥3 MAFs below 0.20 making up ≥10% of contexts at depth ≥50, or ≥3 sites
  or phased windows with ≥3 alleles or haplotypes each having ≥2 first
  copies. False requires a stable dosage, a clear loss and no such excess
  alleles or haplotypes. Neither result establishes pooling status.

See [windows](../src/profile/windows.rs), [likelihoods](../src/profile/spectrum.rs)
and [known controls](../src/profile/spectrum_tests.rs).

### Conditional parental contributions

Read `evidence.conditional_dosage.two_parent_ratio` **only** for a design
with two parental sequences at nonduplicated loci and equal expression per
copy in the main component. AB and AAB would contribute RNA in ratios
`1:1` and `2:1` respectively. Folding loses parental identity. The number
of chromosome sets and contributors remains unidentified. For example,
an equal AA + BB pool can reproduce AB exactly. AB with allele-specific
expression can reproduce AAB exactly. Similar expressed copies can imitate
either. A value describes compatibility under these assumptions. It cannot
establish that the assumptions hold.

* `replicated_by_depth` gives counts in disjoint retained-depth bands
  8–19 and ≥20, requiring at least two first copies per allele as in
  `spectrum_fit`. Require ≥24 total and ≥12 deep. Otherwise `fits` is empty,
  the numerical support and ratio are null and `abstention` is
  `too_few_replicated_contexts`. The original dosage fit still needs 24 deep.
* Each fit uses **all** these contexts at the stated `rho` (0 or 0.015).
  For a folded frequency p use the same conditional probability q and
  diffuse mass u as above. Sum log((1−w)q + wu) across sites. Take the
  better total at w = 0.02 or 0.25 as S(p). The nuisance weight applies
  to the whole set. It allows some departures from a common frequency.
  It gives no estimate of a donor's RNA share.
* Let K be the best S on the existing grid including the four exact
  fractions. Compare with M, the best of pure diffuse and equal-site
  mixtures of halves with thirds, quarters with halves, or sixths with
  thirds and halves, each at w = 0.02, 0.25, 0.50 or 0.75. B is the best
  high-background model over all singles and mixtures at w ≥0.50,
  including pure diffuse. Fold and condition before mixing.

| Field in each fit | Total log likelihood difference in nats |
|---|---|
| `equal_minus_two_to_one` | S(1/2) − S(1/3). Positive favors equal contributions within the pair |
| `mode_minus_mixed_or_uniform` | K − M. Negative favors the mixture or uniform comparison |
| `mode_minus_high_background` | K − B. Nonpositive leaves no winning low-background mode |

Require K − M ≥3 and K > B at both dispersions for frequency support.
`minor_fraction_support` then spans the lowest to highest grid fractions
within three nats of K at **either** dispersion. Gaps inside the range
are possible. `compatible_fractions` lists the exact candidates among
1/2, 1/3, 1/4 and 1/6 within three nats at **both** dispersions, subject
to a depth check. Refit separately within each band and exclude a candidate
if K − S(p) >3 or max(M, B) − K >3 there. An empty list means no such
fraction. Both fields are null without frequency support. These summaries
can describe a stable frequency even when linked observations rule out
the two-path interpretation. Neither the range nor the three-nat margin
has calibrated sampling coverage. Repeated molecules, overlapping contexts
and sites in one transcript can exaggerate separation.

Treat the list as a check for compatibility only. In the synthetic study
even a 0.12 minor contribution sometimes admitted 1/6, and 0.28 often
admitted 1/4 in sparse data. A null ratio with a listed fraction still
means the parental comparison abstained. Near-equal contributions can
also pass the 1:1 comparison despite allelic imbalance.

For a non-null ratio the corresponding fraction must be compatible, itself
beat M by ≥3 and B strictly, beat each other exact fraction by ≥3, and
beat the other parental model by ≥3 again at depth ≥20. Require both
dispersions throughout. The depth check reuses observations and adds no
independent likelihood. Any replicated extra allele or extra linked
haplotype, positive `heterogeneous_excess` or different non-null
`dosage_pattern` vetoes the ratio. `abstention` gives a reason for a null
and is null for a ratio. A large pairwise difference alone is insufficient.

| Reason after meeting the count floors | Interpretation |
|---|---|
| `extra_alleles_or_haplotypes` | Replicated observations conflict with the two-path assumption |
| `conflicting_spectrum` | An existing spectrum call conflicts with the proposed explanation |
| `diffuse_or_mixed` | The main mode or the proposed ratio fails the M or B comparison |
| `off_ratio_or_skew` | The free frequency improves on the proposed ratio by more than three nats |
| `competing_ratios` | Another fixed fraction is too close or favored |
| `weak_or_conflicting_depth_evidence` | The deeper comparison is weak or a band contradicts the proposed explanation |

The [calculation](../src/profile/conditional.rs) uses the existing bounded
counts and probability grid. It adds no replay and supplies no signal to
assembly or phasing. See the [synthetic assessment](diversity_dosage.md) for
coverage, confounders and commands. There is no biological calibration.

## Catalog and expression proxies

Index canonical A/C/G/T 25-mers in the catalog prefix. `repeat_position_fraction`
measures the fraction of sampled positions whose word occurs multiple times
within that transcript. `paralog_homeolog_shared_fraction` measures the
fraction whose word occurs in multiple transcripts. The two sets can overlap.
Isoforms, alleles, duplicated contigs and conserved domains can all contribute.
Missing or collapsed copies in the assembly limit sensitivity.

For `alternative_splicing_gap_fraction`, use words occurring once in each
of exactly two transcripts. Require consistent orientation, strictly ordered
matches and nonoverlapping outer anchors in both transcripts. Among these
transcript pairs, count those where the spans between the outer anchors
differ by at least 20 bases. This measures an internal length difference
compatible with alternative exon usage. Indels, paralogs and assembly errors
can mimic it. Balanced length changes and complex or high-copy alternatives
can be missed. Without a genome this cannot identify splice junctions.

For coverage on the catalog, use only anchors unique in the sampled catalog
prefix. Require all matching unique anchors in a fragment to agree on one
transcript and one orientation after reversing R2, with at least two distinct
positions. Each position receives at most one hit per fragment. This is a
local exact-match proxy sensitive to sequencing errors, variants and catalog
truncation. It performs no probabilistic allocation of ambiguous fragments.

* `expression_depth_p10` and `expression_depth_p90` summarize mean fragment
  hits per unique anchor over positive-depth transcripts with at least eight
  unique anchors. `expression_dynamic_range` is their ratio when at least
  two transcripts qualify. This is a relative coverage proxy. It does not
  estimate TPM or account for uncatalogued transcripts.
* Use the effective genetic code and start policy to orient transcripts
  with a predicted complete ORF of at least 100 amino acids. Exclude strand
  ties and dual-use stop tables 27, 28 and 31. `strandedness_sense_fraction`
  divides sense R1 or SE fragment votes by all oriented votes. PE and
  unknown-layout archive singletons have no direction vote. `strand_absolute_skew`
  averages `|forward - reverse| / (forward + reverse)` over transcripts
  with at least ten direction votes, even without an ORF. It cannot name
  the sense strand. Check target concentration, ORF predictions and sampling
  noise before interpreting either measure.
* `degradation_3prime_share` uses oriented transcripts with at least four
  unique anchors in each terminal quarter and eight fragments touching
  either terminal quarter. Divide hits in each quarter by its anchor count.
  Average the fraction of combined end depth at the 3′ end equally across
  eligible transcripts. Poly(A) selection, priming, fragment lengths,
  incomplete assemblies and expression changes can produce the same bias.
  This measure cannot assign RNA integrity scores.

## Reproducible checks

The synthetic results and resource measurements below come from earlier
development studies of the profile and conditional dosage.

Run `cargo test --locked --offline -p mintx --bin mintx --test cli_profile -j 4`
from the project root. The controls cover paired disagreement, quality masking,
monomorphic denominators, MAF, two versus four physically linked combinations,
coverage, oriented ends, shared blocks, catalog gaps, path conflicts, default
output equivalence and sample resume. These are implementation checks.
Calibration on independent biological data remains a separate task.

A CLI check with 60 synthetic 840-base pairs of sources, SNPs every 41 bases
and 60,000 SE100 fragments per library (seed 762, error 0.003) recovered the
four single-mode patterns. The fit abstained for no variants and for a 9%
minor mode. Only a spread of minor frequencies from 6% to 49% gave excess
heterogeneity. These outcomes describe the simulated RNA counts.

### Earlier resource pilot

These measurements predate the additional spectrum fits. The following
commands reproduce the workload with the built-in simulator.
Use a fresh output directory for each invocation.

```sh
cargo build --locked --offline --release -j 2
mintx=target/release/mintx
"$mintx" simulate -o input --model isoform --genes 20 --isoforms-per-gene 2 \
  --fragments 20000 --read-len 100 --frag-mean 170 --expression-model geometric \
  --expression-dynamic-range 30 --error-rate 0.003 --seed 73
"$mintx" assemble -1 input_1.fq -2 input_2.fq -t 2 -o off/tx.fa
"$mintx" assemble -1 input_1.fq -2 input_2.fq -t 2 -o on/tx.fa --profile-out on/profile.json
```

One local pilot used the same Rust 1.100.1 release binary on Darwin 27.3.0
arm64. The shell was zsh 5.9 with `time` and `TIMEFMT='%*E wall %M maxrss'`.
After one warm-up per mode, five paired runs alternated which mode went first.

| Mode | Median wall seconds (range) | Median process peak RSS in MiB (range) |
|---|---:|---:|
| Defaults | 0.137 (0.135–0.142) | 32.4 (32.0–33.3) |
| With profile | 0.313 (0.308–0.316) | 51.6 (51.5–52.7) |

The additional replay and analysis cost 0.176 s and 19.2 MiB at the medians
(2.28× time and 1.59× peak RSS overall). All seven default files agreed
byte for byte across the 12 runs after excluding only `*_ms` rows from the
run report. All six profiles were byte-identical. The simulator produced
too little unambiguous evidence for bias fitting, so every run used neutral
weights. Short synthetic runs on a shared host give only a local cost check.
They leave performance on large, complex plant libraries unresolved.

### Cost and equivalence check for conditional dosage

Use the [dosage study shell](diversity_dosage.md#reproduce). For a paired
comparison, build once before the change and save the Q20 executable with
`cp "$CARGO_TARGET_DIR/release/mintx" "$work/before"`. Repeat the same
`cargo build --locked --offline --release -j 4` with the change. Run the
following from the root in that shell. The helper uses `wait4` on each
child and counts peak RSS in KiB before conversion to MiB.

```sh
export before="$work/before" after="$mintx"
for block in 1 2 3
do
"$py" -BS - >"$work/cost-$block.log" <<'PYTHON'
import gzip, json, os, statistics, tempfile
from pathlib import Path
from bench import diversity_dosage as d

versions = [os.environ['before'], os.environ['after']]
median = statistics.median
profile = ['--profile-out', 'p.json']
phase = ['--phased-out', 'a.fa.gz']

def run_pairs(case, loci, modes):
    common = {}
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        d.reads.write_reads(root, d.reads.generate(case, 82371, loci))
        for mate in d.reads.MATES:
            with gzip.GzipFile(root/(mate+'.gz'), 'xb', mtime=0, compresslevel=1) as gz:
                gz.write((root/mate).read_bytes())
        for flags in modes:
            rows = [[], []]
            for i in range(9):
                for j in ([0, 1] if i % 2 else [1, 0]):
                    cmd = [versions[j], 'assemble', '-1', '../r1.fq.gz', '-2', '../r2.fq.gz',
                           '-o', 'main.fa', '-t', '1', '--no-default-outputs', *flags]
                    with tempfile.TemporaryDirectory(dir=root) as path:
                        work = Path(path)
                        log, t = d.runtime.measure(cmd, work)
                        products = {p.name: p.read_bytes() for p in work.iterdir()}
                    names = {'stderr', 'main.fa'} | {s for s in flags if not s.startswith('-')}
                    assert names == products.keys()
                    if 'p.json' in products and j:
                        text = products['p.json'].decode()
                        doc = json.loads(text)
                        d.profile.check_conditional(doc['evidence']['conditional_dosage'],
                                                    doc['evidence']['spectrum_fit'])
                        assert common.setdefault('extended', text) == text
                        key = '    "conditional_dosage": '
                        pos = text.index(key)
                        _, end = json.JSONDecoder().raw_decode(text, pos + len(key))
                        assert text[end:end+2] == ',\n'
                        products['p.json'] = (text[:pos] + text[end+2:]).encode()
                    assert log.count('mintx phase: ') == int('a.fa.gz' in products)
                    if 'a.fa.gz' in products:
                        assert gzip.decompress(products['a.fa.gz'])
                    for k, v in products.items():
                        slot = (k, 'a.fa.gz' in products) if k == 'stderr' else k
                        assert common.setdefault(slot, v) == v, (case.name, flags, i, j, k)
                    if i:
                        print('trial', case.name, flags, i, j, t)
                        rows[j].append((t['elapsed_s'], t['user_s']+t['system_s'], t['peak_rss_kib']/1024))
            print('medians', case.name, flags, [list(map(median, zip(*v))) for v in rows],
                  [median(b[k]/a[k] for a,b in zip(*rows)) for k in range(3)], flush=True)

high = d.CASES['high']
run_pairs(high, d.panel.population(high, 82371, False), [profile])
case = d.panel.Case('prefix_background5', variation=0.0025)
run_pairs(*d.parental(case, list(d.large(case, 82371)), 82371, True, 5),
          [[], profile, phase, profile+phase])
PYTHON
done
```

The local check used arm64 Darwin 27.3.0, Rust 1.100.1, Python 3.11.17
and one assembly thread. Both libraries used compressed PE100 reads.
`high` had 9,600 pairs and 2% source variation. The 100,000-pair AAB
library had 0.25% variation and dispersed expression every fifth locus.
Each block warmed up both executables once per workload and alternated
their order over eight measured pairs. Pool the three blocks' `trial` rows
by workload, pairing on block and iteration. Version 0 is the Q20 build
and 1 adds conditional dosage. CPU is user plus system time. Percentages
are medians of 100 × (new / old − 1) across the 24 pairs for each measure.

| Input and optional outputs | Wall seconds, old → new | CPU seconds, old → new | Peak MiB, old → new | Paired change in wall / CPU / peak |
|---|---:|---:|---:|---:|
| High variation, profile | 0.1808 → 0.1776 | 0.1695 → 0.1691 | 42.8 → 42.8 | +1.05% / +0.44% / +0.71% |
| 100k, neither | 0.3310 → 0.3276 | 0.3107 → 0.2994 | 33.2 → 32.8 | +0.70% / −1.55% / −1.03% |
| 100k, profile | 1.1084 → 1.1096 | 1.0492 → 1.0536 | 58.1 → 57.3 | +0.04% / −0.58% / −1.63% |
| 100k, phased | 1.9926 → 2.0387 | 1.8614 → 1.8408 | 71.6 → 71.3 | +3.53% / −0.76% / −0.90% |
| 100k, both | 2.4757 → 2.3860 | 2.1596 → 2.1727 | 73.7 → 74.5 | −0.53% / −0.52% / −0.68% |

The time and memory columns give separate medians. Their ratios can differ
from the paired changes. The middle half of paired wall changes at 100k
ran from −1.94% to +1.33% with profiling alone and −4.99% to +3.13% with
both outputs (inclusive quartiles). All observations were retained. One
combined pair took 2.835 and 6.087 seconds with 2.175 and 2.244 CPU seconds
respectively. The discrepancy was largely outside measured CPU time.
These local checks showed no substantial median profiling regression.
They leave large-library performance and wall-time outliers unresolved.

Across 270 executions including warm-ups, primary FASTA and compressed
phased FASTA matched byte for byte wherever comparable. Stderr matched
within phase mode. Extended profiles were identical with and without
phasing. Removing just the new object and its separator recovered the old
JSON bytes including original floating point text and null reasons.
