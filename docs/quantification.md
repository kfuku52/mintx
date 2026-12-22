# Experimental transcript quantification

```bash
mintx assemble -1 sample_1.fq.gz -2 sample_2.fq.gz -o catalog.fa --quant-out sample.tsv
mintx quant --transcripts catalog.fa -1 sample_1.fq.gz -2 sample_2.fq.gz -o replay.tsv
```

Use the same FASTA and library to reproduce the first table. A catalog can
also come from another assembler. Keep the entire catalog fixed when comparing
samples. Each invocation quantifies one library. Both commands accept single
reads or inward-facing pairs and use either strand. `-t` defaults to 4.
Input FASTA identifiers are the first whitespace-delimited tokens and must be unique.

The integrated command rereads regular files after publishing the primary
assembly and dropping its graph. The report's assembly times exclude this pass.
If quantification fails, the published assembly remains usable. The quantification
table is written atomically. Omitting `--quant-out` avoids the extra pass.

## Optional graph refinement

```bash
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o raw.fa --refine-report preview.tsv
mintx assemble -1 R1.fq.gz -2 R2.fq.gz -o selected.fa --refine \
  --refine-report decisions.tsv --filtered removed.fa --quant-out selected.tsv
```

For paired eukaryotic reads, the first command reports proposed decisions and
keeps the ordinary assembly. The second applies those decisions, then quantifies
the retained FASTA. Omit `--quant-out` to avoid reading the library again.
The filter is experimental and off by default. It can remove true short
transcripts or evidence for a splice junction. It conflicts with
`--keep-short-fragments`.

The graph pass records the first occurrence of each oriented segment per
fragment after simplification. It skips empty observations, observations
containing both orientations of a segment, and those with more than 64
distinct oriented segments. A candidate must contain the observed segments
in order on one strand. Gaps are allowed. Each compatible fragment contributes
one count across all compatible candidates. The same EM procedure as below
uses the number of possible graph transitions (length minus k, minimum one)
as a length proxy. These estimates depend on graph pruning. Use the separate
FASTA quantification pass for TPM.

| Graph report column | Meaning |
|---|---|
| `candidate` | ID in the unfiltered candidate FASTA for this configuration |
| `transcript` | Published ID, or `.` if removed by refinement |
| `length` | Candidate length in bases |
| `unique` | Fragments compatible with only this candidate |
| `ambiguous` | Shared fragments before allocation, counted fully for each compatible candidate |
| `estimated` | Unique plus fractionally allocated fragments |
| `decision` | `weak_short`, `unresolved` or `keep` |

A `weak_short` candidate has fewer than 300 bases, no fragment bridge and
an estimated count below two with a margin of 0.000001. A connected group
of candidates sharing fragments is marked `unresolved` and retained if none
has unique support or if the group failed to converge. An isolated candidate
without any support has a count of zero. All other candidates are kept.
When the filter is applied, `--filtered` includes these rejections with
`reason=refinement`, and `--report` includes `filtered_refinement_records` and
`filtered_refinement_bases`. The GFA paths, confidence table, representatives
and FASTA quantification use the final transcript IDs.

## Table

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

The [development and validation results](abundance_refinement_2026-12-22.md)
include synthetic count errors, real library comparisons, and losses in
splice-junction recovery after filtering.
