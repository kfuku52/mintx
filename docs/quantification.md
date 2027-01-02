# Transcript quantification

MinTx estimates fragment counts and transcripts per million (TPM) from short
reads against a fixed transcript catalog. Short and hybrid `mintx assemble` runs quantify
the full final assembly by default. With `-o catalog.fa`, they write
`catalog.quant.tsv` and `catalog.representative-quant.tsv`. See the
[output controls](guide.md#outputs) for other names and gzip behavior. `mintx quant` accepts an existing FASTA
from MinTx or another assembler.

By default, both commands test for **fragment-end sequence bias and fragment
GC bias** in each short-read library. MinTx applies only the factors supported
by the reads. Use `--no-bias` to disable both tests. Bias settings are
independent of trimming. The Rust API's option defaults are unchanged.

```bash
mintx assemble -1 sample_1.fq.gz -2 sample_2.fq.gz -o catalog.fa --quant-out sample.tsv
mintx quant --transcripts catalog.fa -1 sample_1.fq.gz -2 sample_2.fq.gz -o replay.tsv
```

See [read inputs](read_inputs.md) for interleaved pairs, stdin, BAM and
local or downloaded SRA libraries. Use the same catalog FASTA, library
and quality format to reproduce the first table. Keep the entire catalog fixed
when comparing samples. Each invocation quantifies one library. Both commands
accept single reads or inward-facing pairs and use either strand. `-t` defaults to 4.
Each transcript FASTA header must contain a nonempty, unique ID as its first whitespace-delimited token.
Single-end FASTQ goes through the same [inline barcode check](v3.md#single-end-inline-barcodes)
in assembly, integrated quantification and standalone quantification.
Both commands default to [`--trim auto`](v3.md#short-read-preprocessing).
The integrated pass inherits the assembly setting. On standalone replay,
match that setting and the effective quantification limit. Use `--trim on`
to require per-base scores, `--trim off` to reproduce the previous read
handling or [`--trim-quality`](v3.md#optional-quality-trimming) alone for
legacy quality clipping.

Use the full fit to [rank transcripts](v3.md#ranking-a-catalog)
under a base or record limit. `mintx select --require-fragment-support`
keeps transcripts with at least one unique or ambiguous assignment, including
those whose fitted count rounds to zero. Both `quant` and `assemble` support
a cooperative [process RSS budget](v3.md) via `--max-memory`.

With more than one thread, the reader also collects assignments in input
order. The other threads place reads. At the default budget this gives three
mapping workers when four CPUs are available. One thread runs serially.
See the [runtime, memory and output checks](quantification_performance_2026-12-22.md).
The [0.12.2 fixed-catalog measurements](cli_performance_0.12.2.md#fixed-catalogs)
cover that version's defaults, legacy quality trimming and bootstrap
estimates. Use `--trim off` to match 0.12.2's default input handling.

## Short-read bias correction, quality scores and bootstraps

The positive flags `--seq-bias` and `--gc-bias` now use the same safeguards
as automatic correction. They select which preferences to test. MinTx checks
each end and GC separately, so results can differ from earlier flagged runs.

| Bias flags | Preferences tested |
|---|---|
| None, or `--seq-bias --gc-bias` | Both fragment ends and whole-fragment GC |
| `--seq-bias` alone | Both ends only |
| `--gc-bias` alone | GC only |
| `--no-bias` | None. Conflicts with either positive flag. |

These settings apply to `quant` and to the short-read pass of `assemble`.
On `assemble`, these options require at least one active abundance table.
With `--no-default-outputs`, request `--quant-out`, `--representative-quant` or both. Assembly itself and long-read counts are
unchanged. Repeat the same options on replay.
`--quality-aware` is independent and off by default. It can be combined
with any row above, including `--no-bias`.

```bash
mintx quant --transcripts catalog.fa -1 R1.fq.gz -2 R2.fq.gz -o uncorrected.tsv --no-bias
mintx quant --transcripts catalog.fa -1 R1.fq.gz -2 R2.fq.gz -o fit.tsv.gz \
  --quality-aware \
  --bootstraps 30 --bootstrap-out draws.tsv.gz --bootstrap-seed 42
```

* `--seq-bias` learns separate preferences for the first three bases at
  each end, read inward in fragment orientation. For a singleton, the
  aligned read defines both ends. Similar prefixes share information.
* `--gc-bias` learns a smooth curve over GC percentage in the entire
  aligned span, including the reference sequence between unmerged mates.
* `--quality-aware` uses Phred+33 scores after trimming, mate reversal and
  overlap consensus. It also tries a shared seed per read half. Within
  the usual mismatch limit, a substitution contributes odds
  `(e/3)/(1-e)` relative to a match, with error probability `e` bounded
  between 0.000001 and 0.75. Scores add across mates in log space, rounded
  to 1/16 natural-log unit per mismatch. A called N is uninformative.
  Placements within 14 log units of the best compete, so a low-quality
  error can matter less than a high-quality one. Missing qualities on
  either mate or a `.sralite` input use the default minimum-error rule.
  Auto also ignores Lite-like Q3/Q30 scores.
  Consensus uses the selected base's score. The model assumes independent
  errors and does not recalibrate scores.

With `--quality-aware` and no memory limit, the in-memory index marks
blocks of 64 positions that contain a seed with multiple usable sites.
This costs one byte per block and one offset per transcript. After a
unique seed, MinTx can skip the rest of the seed search if the remaining
bases match exactly and no marked block could add a placement. It still
scores the entire read and retains alternatives found earlier.

Bias fitting samples up to 65,536 uniquely placed fragments per library.
Targets with any retained multi-placement fragment are excluded from
training. Their unique reads may be confined to a particular exon. All
targets remain in the abundance fit.

Alternating blocks of 64 start positions form two folds, keeping copies of
a start together. Each fragment has four uniform legal controls in its fold
on the **same transcript, strand and span**. Regularized logistic regression
compares starts within these matched sets so transcript abundance cancels.
Each fold predicts the other. Each end and GC must separately improve the
held-out log probability in both directions, with a combined gain exceeding
three times the square root of the sum of squared gains per distinct start.
The same test must also pass when every transcript has equal total weight.
For this check MinTx divides each start's gain by the number of sampled
fragments on its transcript before summing or squaring. This reduces the
influence of a preference seen only on a few deeply sampled transcripts.

Predicting individual starts can still give misleading effective lengths.
For each target, the fit checks observed against predicted counts in eight
relative position bins. It excludes targets from training when the sum of
squared residuals exceeds four times the expected sum under the matched
model. The remaining sample must retain a majority of the eligible start
locations and include at least 128 fragments and 32 distinct starts.

MinTx refits supported factors together and scales each factor's log
preferences before normalizing the weights. Two quantities determine
how much of the fitted effect to apply.

* **Predictive support.** Divide the combined gain by the square root of
  the sum of squared start gains under each weighting scheme. The lower
  of the two scores sets the strength for that factor. A smooth cubic
  curve rises from zero at 3 through half strength at 4.5 to full strength
  at 6, with zero slope at both ends.
* **Training coverage.** Multiply that strength by the fraction of assigned
  fragments estimated to be eligible for training, divided by 0.99 and
  capped at one. This allows up to 1% incidental exclusions. MinTx estimates
  the fraction by multiplying the share of all assignments with a unique
  placement by the share of the original reservoir that survives all
  training filters. Filling the reservoir alone causes no reduction.

For example, `sequence end 1=active, sequence end 2=neutral, GC=neutral`
on standard error means only the first end affected the estimates. When
any factor is active, MinTx also reports the applied strengths from zero
(neutral) to one (full effect). MinTx explains why a tested factor stayed
neutral. This is a routine outcome. An unrequested factor is marked `off`.

Sparse data, uneven coverage, extensive sharing or little variation within
transcripts can hide real biases. The two weighting schemes use the same
held-out starts. If few transcripts provide informative contrasts, they
cannot establish how well a preference transfers to other transcripts.
Compare with `--no-bias` to check sensitivity to the fitted correction.

The fitted preferences multiply placement likelihoods in EM. Effective
lengths use the same weights summed over legal starts, averaged over
fitting spans and floored at one. Large grids use up to 8,192 windows
per target. A span allocated at least as many draws as legal starts uses
each start once with the span's allocated weight. Strand-specific rates
are combined using observed strand fractions smoothed toward the library
mix. This changes TPM even for uniquely assigned reads.

For large libraries MinTx can use up to four of the requested threads for
this calculation after read placement has finished. Each target keeps its
own deterministic sampling order. The number of threads does not change
the effective lengths or the order of the output. With `--max-memory`,
MinTx computes these lengths on one thread with one reusable workspace.

Supply a positive `--bootstraps N` and a distinct `--bootstrap-out PATH`
together. The optional unsigned 64-bit `--bootstrap-seed` defaults to zero.
Each replicate draws as many fragments as were assigned, with replacement
from weighted and unweighted equivalence classes in proportion to their
counts. EM runs again with placements, features and effective lengths fixed.
MinTx reuses the same length-adjusted weights for every draw. It rebuilds
the connected groups from classes with positive counts in that draw, so
omitting the only link between two groups lets them converge separately.
The main estimates stay unchanged. If any bootstrap EM fits reach the
iteration limit before convergence, one warning reports their count.
All replicates retain their original numbers and rows. Replicates measure
fragment sampling variation conditional on the catalog and fit, excluding
assembly and model-fitting uncertainty.

The atomic TSV has columns `Replicate`, `Name`, `NumReads`, `TPM` in that
order. Replicates stream one at a time starting at 1. Each includes every
transcript in FASTA order, with zeros for unsupported rows. A `.gz` suffix
selects gzip. Both models and draws are deterministic across thread counts.

## Choosing the read prefix

`--max-reads N` counts one biological read per singleton and two per pair.
Alternatively, `--max-bases N` counts the original lengths of all biological
reads, including both mates before clipping or filtering. In either case
the abundance table counts a pair as **one fragment**. MinTx includes an
exact fit and stops before the first fragment that would exceed the budget.
The [prefix rules](read_inputs.md#short-read-limits)
apply independently to each pass, including sampling. Omit the limit for the
whole library. To assemble on all pairs and quantify the first 50,000 pairs,
then repeat that fit with standalone `quant`, use these commands.

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz --max-reads 100000 --assembly-max-reads unlimited \
  -o full.fa.gz --quant-out subset.tsv.gz
mintx quant --transcripts full.fa.gz -1 R1.fq.gz -2 R2.fq.gz --max-reads 100000 -o replay.tsv.gz
```

On `assemble`, choose one common limit and optionally replace it for each
pass. Use `--assembly-max-reads` or `--assembly-max-bases` for assembly and
`--quant-max-reads` or `--quant-max-bases` for quantification. Each takes
a positive integer or `unlimited`. For example, this assembles up to
100,000 reads and quantifies up to 15 billion bases from the same library.

```bash
mintx assemble -i local.sra --max-reads 100000 --quant-max-bases 15000000000 \
  -o catalog.fa.gz --quant-out abundance.tsv.gz
mintx quant -i local.sra --transcripts catalog.fa.gz --max-bases 15000000000 -o replay.tsv.gz
```

With no common limit, `--assembly-max-reads 100000` alone leaves quantification unrestricted.
The quantification override controls both tables, including runs with only
`--representative-quant`. To reproduce the fit, use the effective quantification
limit on standalone `quant`.

A `.gz` suffix selects gzip for each result independently. MinTx accepts
compressed transcript FASTA, representative maps and `select --support`
tables. `quant` validates plain and gzipped representative maps row by row
without writing a decoded TSV to disk.

### Reusing reads

The integrated command rereads regular files or replays FASTX streams after publishing the primary
assembly and dropping its graph. The report's assembly times exclude this pass.
If quantification fails, the published assembly remains usable. Each
quantification table is written atomically. Use `--no-quant` to skip both tables and the extra pass.

For regular gzip FASTA or FASTQ files, a corrected assembly can keep up to
128 MiB of packed fragments for the fit. These contain the retained merged
or separate reads **after** preprocessing and **before** substitution
correction. The fit reuses them without trimming them again. MinTx reopens each
file and checks the SHA-256 of the compressed bytes read during assembly,
including any read-ahead. A full pass must still reach the same end of file.
A change or a failed check sends quantification through the regular reader.

This saves a second decompression and mate comparison when the assembly
and quantification limits match. Retaining the fragments longer can raise
peak memory. Different limits, quality-aware scoring, a memory budget,
explicit disk fragment storage and the experimental short-study build use
the regular reader. Large inputs may also skip reuse.

## Representative groups

```bash
mintx assemble -1 A_1.fq.gz -2 A_2.fq.gz -o all.fa \
  --representatives reps.fa --representative-map groups.tsv \
  --quant-out A.tx.tsv --representative-quant A.groups.tsv
mintx quant --transcripts all.fa -1 B_1.fq.gz -2 B_2.fq.gz -o B.tx.tsv \
  --representative-map groups.tsv --representative-quant B.groups.tsv
```

`--no-representatives` disables the group table and map while keeping
transcript estimates. To request just group totals alongside the two FASTAs,
use `--no-default-outputs --representatives reps.fa --representative-quant totals.tsv`.
When both tables are enabled, they
share one fit on **all** transcripts. A read assigned to several transcripts
contributes only its fractional allocations. Group totals are calculated
before rounding. Quantification leaves the [ORF-based representative choice](v3.md#representative-transcripts)
and FASTA IDs unchanged.

`quant` reads the saved map. Supply both group options together and keep the
full FASTA and map paired across libraries. Map rows can be reordered. Every
transcript must occur exactly once with its FASTA length, and each
representative must map to itself. Before writing output, `quant` checks that
`orf_aa` in every row is an integer from zero through `floor(length / 3)`.
It does not translate sequences or detect sequence changes that preserve IDs
and lengths. Quantifying `reps.fa` alone changes the available targets and can
lose reads unique to other isoforms.

The table lists one row per representative in full FASTA order, including
groups with zero support.

| Column | Meaning |
|---|---|
| Name | Representative transcript ID |
| Length | Representative length in bases |
| Isoforms | Number of members including the representative |
| NumReads | Sum of estimated fragment counts for all members |
| TPM | Sum of member TPM values, each based on its own effective length |
| RepresentativeTPM | TPM of the selected transcript alone |
| RepresentativeFraction | RepresentativeTPM divided by group TPM, or zero when the group TPM is zero |

Group and transcript tables have the same total fragment count and total
TPM up to rounding. These groups are inferred from graph overlap. Similar
genes can share a group, and transcripts from one gene can form several groups.
See the [eight-library group totals and representative selection experiment](representative_expression_2026-12-22.md).

## Transcript table

Each FASTA record has one row in input order, including unsupported transcripts.
Count one fragment per pair or single read.

| Column | Meaning |
|---|---|
| Name | Transcript ID |
| Length | Transcript length in bases |
| EffectiveLength | Mean number of possible starts for observed insert lengths that fit the target, weighted when bias correction is active. Falls back to target length if there are none. |
| TPM | Estimated fragments divided by effective length and scaled to a sum of one million. All zero if nothing maps. |
| NumReads | Estimated fragment count, including fractional assignments |
| UniqueFragments | Fragments with only this target retained |
| AmbiguousFragments | Fragments with multiple retained targets including this one, counted in full for each target |

Only NumReads sums to assigned fragments, up to decimal rounding. Standard
error gives the assigned and total fragment counts and warns if the iterative
estimate did not converge. The total includes fragments discarded by
preprocessing. Auto and on report dropped fragments and clipped bases
separately for each pass. Identical sequences can yield perfectly symmetric
estimates even when only one isoform was present.

## Method and limits

1. Reuse the assembler's input checks, adapter handling and paired overlap
   consensus. No substitution correction or graph pruning is applied here.
2. Index closed syncmers (k = 25, s = 11). Try a rare matching seed from each
   half of the read, skipping keys with more than 64 occurrences. For a seed
   with two to eight sites, the search can stop scanning that half
   if every site matches through the last 25-mer centered in it. No later
   seed in that half can be rarer. Verify full ungapped placements with
   at most 5% mismatches. For unmerged pairs require
   inward-facing placements with a span up to 2,000 bases. By default
   retain minimum-error ties. Count repeated placements to one target only once.
3. Learn an insert histogram where all retained placements agree on the span.
   When spans disagree across targets, weight the best-supported placement
   on each target by the observations within five bases plus one. Collapse
   equivalent assignments. Fit counts by expectation maximization with
   effective length correction, independently for each connected group of
   candidates linked by shared fragments. Near the step limit, a stalled
   group of up to 32 targets also tries moving mass from the largest loss
   to the largest gain in the last ordinary EM step. Ties share the transfer
   equally. A line search maximizes likelihood along that direction while
   retaining unique counts and positive support. The better of this proposal
   and squared extrapolation goes through an EM step and must match or
   improve the ordinary fit's likelihood.

   Only two successive ordinary EM steps can confirm convergence. Their
   total absolute difference must be less than 10⁻⁷ of the group's assigned
   count. The limit remains 12,000 steps per group for both the point fit
   and each bootstrap draw. The reported iteration count is the maximum
   across groups.
4. Normalize after fitting the entire catalog. A graph depth is not a TPM.

Reads shorter than 25 bases cannot seed. Errors, repeats, indels, incomplete
assemblies, ambiguous orientations and read-through can affect assignment.
MinTx requires no external index or Salmon installation.

## Validation on fixed catalogs

The [automatic bias correction report](auto_bias_validation_2026-12-25.md)
compares automatic bias correction with `--no-bias` before automatic
trimming became the default. In simulations with both
end-sequence and GC bias, the median total variation distance between
estimated and true TPM proportions fell from 0.32129 to 0.02344 across
seven seeds. The mean absolute error in log2 fold changes between groups
rose slightly (median 0.20512 to 0.20766).

Correction stayed neutral in all seven spike-in libraries. In the UHR/HBR
edgeR analysis, 2 of 9 tested ERCC controls with equal concentrations
remained false positives. These libraries informed development.

The report also tests robustness by splitting two real libraries with
unknown transcript abundances. Correction reduced the distance between
subsets in all 12 splits biased by GC alone or by GC and end sequence
together. Results were mixed for end sequence alone. The distance
increased in five of six random splits.

The [historical validation report](quantification_validation_2026-12-25.md)
predates automatic bias correction and trimming. To match its unflagged
settings, use `--no-bias --trim off`.

The [historical refinement experiment](abundance_refinement_2026-12-22.md)
reports synthetic count errors, real library comparisons and losses in
splice-junction recovery after filtering. The experimental graph filter was removed.
