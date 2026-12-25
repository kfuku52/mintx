# Experimental transcript quantification

```bash
mintx assemble -1 sample_1.fq.gz -2 sample_2.fq.gz -o catalog.fa --quant-out sample.tsv
mintx quant --transcripts catalog.fa -1 sample_1.fq.gz -2 sample_2.fq.gz -o replay.tsv
```

See [read inputs](read_inputs.md) for interleaved pairs, stdin, BAM and
local or downloaded SRA libraries. Use the same catalog FASTA, library
and quality format to reproduce the first table. A catalog can
also come from another assembler. Keep the entire catalog fixed when comparing
samples. Each invocation quantifies one library. Both commands accept single
reads or inward-facing pairs and use either strand. `-t` defaults to 4.
Input FASTA identifiers are the first whitespace-delimited tokens and must be unique.
Single-end FASTQ goes through the same [inline barcode check](v3.md#single-end-inline-barcodes)
in assembly, integrated quantification and standalone quantification.
If assembly used [`--trim-quality`](v3.md#optional-quality-trimming), repeat the
flag on `mintx quant` to reproduce its estimates. The integrated pass already
uses the assembly setting. Use the full fit to [rank transcripts](v3.md#ranking-a-catalog)
under a base or record limit. `mintx select --require-fragment-support`
keeps transcripts with at least one unique or ambiguous assignment, including
those whose fitted count rounds to zero. Both `quant` and `assemble` support
a cooperative [process RSS budget](v3.md) via `--max-memory`.

With more than one thread, the reader also collects assignments in input
order. The other threads place reads. At the default budget this gives three
mapping workers when four CPUs are available. One thread runs serially.
See the [runtime, memory and output checks](quantification_performance_2026-12-22.md).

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

The integrated command rereads regular files or replays FASTX streams after publishing the primary
assembly and dropping its graph. The report's assembly times exclude this pass.
If quantification fails, the published assembly remains usable. Each
quantification table is written atomically. Omit both `--quant-out` and
`--representative-quant` to avoid the extra pass.

## Representative groups

```bash
mintx assemble -1 A_1.fq.gz -2 A_2.fq.gz -o all.fa \
  --representatives reps.fa --representative-map groups.tsv \
  --quant-out A.tx.tsv --representative-quant A.groups.tsv
mintx quant --transcripts all.fa -1 B_1.fq.gz -2 B_2.fq.gz -o B.tx.tsv \
  --representative-map groups.tsv --representative-quant B.groups.tsv
```

`assemble` requires `--representatives` for group quantification. You can omit
`--quant-out` and the map output if you only need group totals. Both tables
share one fit on **all** transcripts. A read assigned to several transcripts
contributes only its fractional allocations. Group totals are calculated
before rounding. Quantification leaves the [ORF-based representative choice](v3.md#representative-transcripts)
and FASTA IDs unchanged.

`quant` reads the saved map. Supply both group options together and keep the
full FASTA and map paired across libraries. Map rows can be reordered. Every
transcript must occur exactly once with the matching length and each
representative must map to itself. ID and length checks cannot detect a
different sequence with the same ID and length. Quantifying `reps.fa` alone
changes the available targets and can lose reads unique to other isoforms.

One row per representative in full FASTA order, including groups with zero support.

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
| EffectiveLength | Mean number of possible starts for observed insert lengths that fit the target. Falls back to target length if there are none. |
| TPM | Estimated fragments divided by effective length and scaled to a sum of one million. All zero if nothing maps. |
| NumReads | Estimated fragment count, including fractional assignments |
| UniqueFragments | Fragments with this single best target among the placements found |
| AmbiguousFragments | Fragments with multiple tied best targets including this one, counted in full for each target |

Only NumReads sums to assigned fragments, up to decimal rounding. Standard
error gives the assigned and total fragment counts and warns if the iterative
estimate did not converge. Identical sequences can yield perfectly symmetric
estimates even when only one isoform was present.

## Method and limits

1. Reuse the assembler's input checks, adapter handling and paired overlap
   consensus. No substitution correction or graph pruning is applied here.
2. Index closed syncmers (k = 25, s = 11). Try a rare matching seed from each
   half of the read, skipping keys with more than 64 occurrences. Verify full
   ungapped placements with at most 5% mismatches. For unmerged pairs require
   inward-facing placements with a span up to 2,000 bases. Retain minimum-error
   ties and count repeated placements to one target only once.
3. Learn an insert histogram where all best placements agree on the span.
   When spans disagree across targets, weight the best-supported placement
   on each target by the observations within five bases plus one. Collapse
   equivalent assignments. Fit counts by expectation maximization with
   effective length correction, independently for each connected group of
   candidates linked by shared fragments. Accelerated steps must preserve
   or improve the likelihood. Stop a group when two successive ordinary
   steps differ by less than 10⁻⁷ of its assigned count in total absolute
   change, or at 12,000 steps. The reported iteration count is the maximum
   across groups.
4. Normalize after fitting the entire catalog. A graph depth is not a TPM.

This is a short-read estimator. Reads shorter than 25 bases cannot seed.
Errors, repeats, indels, incomplete assemblies, ambiguous orientations and
read-through can affect assignment. The model omits sequence and GC bias,
quality-dependent placement probabilities and bootstrap uncertainty. Avoid
interpreting agreement on known catalogs as validation for differential
expression. No external index or Salmon installation is needed to run MinTx.

The [historical refinement experiment](abundance_refinement_2026-12-22.md)
include synthetic count errors, real library comparisons, and losses in
splice-junction recovery after filtering. The experimental graph filter was removed.
