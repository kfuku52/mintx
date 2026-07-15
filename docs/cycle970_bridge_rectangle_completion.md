# Cycle970 bridge rectangle completion

## Objective

Recover a remaining long same-gene isoform from an already generated path
family without relaxing the foreign-source boundary or sacrificing the partial
transcript that is already present. The selection must use only assembly and
read-pair evidence, remain inactive on broad holdouts, and expose its resource
tradeoff explicitly.

## Residual diagnosis

Re-evaluating the Cycle 969 component-spanning candidates found 12 residual
case-by-truth rows that could add a strict one-record full recovery. Only one
surviving candidate was both free of foreign sources and associated with a
final incumbent: unseen Arabidopsis seed 7 candidate 58
(`MinTx_c0_g1_i59`, 3,173 bases), for truth `AT4G25880.4`.

The candidate belongs to a complete 2-by-2 Cartesian family of four paths.
All four share the same terminal read unitigs and native same-gene source, and
combine two first bridges with two second bridges. Three cells already occur
exactly in the final output; only candidate 58 is absent. The target has raw
proper-mate support 170, fractional support 22,800,000, and 0.980448 maximum
25-mer Jaccard against its final gene. Pair-equivalence classes independently
support both target-adjacent edges with 13 and 26 proper-mate pairs; the family
also has 31 and 14 pairs on the other two edges and 131 pairs shared by all
four paths.

Replacing the contained 1,273-base incumbent gained the strict full recovery
but reduced mean transcript coverage and raised the uncontained count.
Appending the 3,173-base completion preserved mean transcript coverage and
the partial incumbent, gained the same strict/full+contained/>=90% recovery,
and improved mean best one-record coverage. The append policy was therefore
selected.

## Implementation

The recall-first default now appends at most one missing cell per final gene
when all of these truth-free conditions hold:

1. exactly four five-member candidates share the same gene, terminal read
   unitigs, and native same-gene source;
2. their two first bridges and two second bridges form a complete 2-by-2
   rectangle with exactly one sequence absent from final output;
3. the target has raw proper-mate support at least 100 and at least 90% of both
   the family's maximum raw and fractional support;
4. the final gene has 4-12 records, exactly one is contained by the target,
   and that incumbent is at most 50% of the target length;
5. maximum final-gene 25-mer Jaccard is at least 0.980; and
6. proper-mate equivalence classes specific to each adjacent rectangle edge
   contribute at least 10 pairs on both edges.

The appended record retains the existing `MinTx_cN_gN_iN` gene and receives
the next isoform number. Its header records the family, incumbent, source,
path, raw/fractional support, both edge supports, added bases, and k-mer
intersection/union. Thirteen fixed-gate and outcome fields extend the stitch
summary from 432 to 445 fields. Final source maps and sequence indices are
built lazily after a complete rectangle with one missing cell is observed.
The separate precise profile remains a no-op.

## Cycle 970 generalization panel

Each partition contains six cases and 300 truths. Resource columns are the
controlled common A1+Y1 measurement and therefore apply only to the all-18
row.

| Cycle | panel | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | common seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 970 | core seeds 1-3 | 0.140000 | 0.173333 | 0.756667 | 0.733333 | 0.795892 | 0.802124 | 525 | 294 | 35 | 0.066667 | 47 | 0.999718 | 0.888098 | n/m | n/m |
| 970 | independent seeds 4-6 | 0.130000 | 0.156667 | 0.730000 | 0.706667 | 0.797832 | 0.799596 | 569 | 298 | 42 | 0.073814 | 50 | 0.999599 | 0.891008 | n/m | n/m |
| 970 | unseen seeds 7-9 | 0.116667 | 0.156667 | 0.746667 | 0.726667 | 0.804834 | 0.823029 | 576 | 299 | 49 | 0.085069 | 63 | 0.999159 | 0.898400 | n/m | n/m |
| 970 | **all 18** | **0.128889** | **0.162222** | **0.744444** | **0.722222** | **0.799520** | **0.808249** | 1,670 | 891 | 126 | **0.075449** | 160 | **0.999492** | 0.892502 | **5.55** | **67.68** |

Across 900 truths, the append gains one strict full, full+contained, and >=90%
single-record recovery. Mean best one-record coverage rises by 0.000625.
Exact recall, mean transcript coverage, chimeric count, gene groups, and both
k-mer metrics are unchanged. One record and one uncontained contig are added;
the chimeric rate falls slightly because the new record is non-chimeric.

## Current tool comparison

This table uses the common Arabidopsis seed-1 and yeast seed-1 reads. MinTx
default is the current option-free recall-first profile, internally
`degraded-recall-full-chase-noisy` and formerly called risky. MinTx precise is
the separate conservative `--component-preset degraded-recall` profile.
Swiss-Prot guidance is off. The Cycle 970 stage is a sequence no-op on this
common pair; the default resource values are newly measured with the final
Cycle 970 binary.

| Cycle | tool/profile | exact sequence | full 1-record | full+contained | >=90% single-record | mean transcript coverage | mean best 1-record | records | gene groups | chimeric | chimeric rate | uncontained | k-mer precision | k-mer recall | seconds | peak RSS MB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 970 | **MinTx default (recall-first; formerly risky)** | **0.140000** | **0.190000** | **0.750000** | **0.750000** | **0.783202** | **0.800611** | 189 | 100 | 10 | **0.052910** | 16 | **0.999835** | 0.887093 | **5.55** | **67.68** |
| 970 | MinTx precise (conservative) | 0.090000 | 0.090000 | 0.490000 | 0.480000 | 0.734839 | 0.719820 | 119 | 96 | **5** | **0.042017** | **5** | **1.000000** | 0.820913 | **2.85** | **52.6** |
| 970 | rnaSPAdes 4.3.0 | 0.090000 | 0.110000 | 0.570000 | 0.560000 | 0.572039 | 0.588635 | **85** | 85 | 22 | 0.258824 | 24 | 0.995223 | 0.945043 | 8.06 | 115.1 |
| 970 | Trinity 2.15.2 | **0.140000** | **0.190000** | 0.600000 | 0.600000 | 0.566114 | 0.615458 | 110 | 83 | 46 | 0.418182 | 51 | 0.994067 | **0.959734** | 364.47 | 659.3 |
| 970 | RNA-Bloom 2.0.1 | 0.120000 | 0.140000 | 0.610000 | 0.590000 | 0.636585 | 0.649229 | 99 | 5* | 26 | 0.262626 | 28 | 0.995733 | 0.942979 | 15.46 | 1,391.6 |

`*` RNA-Bloom headers do not expose comparable gene identifiers, so this is a
file-level parser grouping rather than a biological gene-call count.

MinTx default ties Trinity on exact and strict-full recall and leads all three
external assemblers on full+contained recall, >=90% single-record recall, both
coverage means, k-mer precision, chimeric rate, and uncontained count. It is
1.45x faster and uses 41% less peak RAM than rnaSPAdes on the common pair.
Broad k-mer recall remains the main quality deficit.

## Generalization, determinism, and resources

Only unseen Arabidopsis seed 7 changes among the 18 cases; the other 17 FASTA
files are byte-identical to Cycle 969. The structural detector selects no
candidate in six human/mouse holdouts or precise Arabidopsis/yeast. Fresh
Arabidopsis contains a missing rectangle but its candidate contains two final
records, so the incumbent-specific gate rejects it. All ten holdout FASTA
files remain byte-identical to Cycle 969.

The changed unseen-A7 FASTA and 445-field summary each had one SHA-256 across
nine reruns. All 18 final FASTA files and summaries, and all ten holdout FASTA
files and summaries, are byte-identical between the final lazy implementation
and the pre-optimization Cycle 970 implementation.

Two independent fixed-binary A/B sets supplied 16 interleaved measurements per
version on common A1+Y1. Cycle 969 median wall time and decimal peak RSS were
5.595 seconds and 66.11 MB; Cycle 970 measured 5.545 seconds and 67.68 MB.
Runtime improves by 0.9%, while median peak RSS rises by 1.58 MB (2.4%). The
individual eight-run sets varied in RAM direction, so this is reported as a
small observed memory cost, not assumed to be a deterministic regression.
Every measured A1/Y1 FASTA was byte-identical.

## Verification

- the all-18 output changes only unseen-A7 and matches the append
  counterfactual;
- all ten broader holdouts are byte-identical no-ops;
- the final stitch summary has 445 fields in both header and data rows;
- `cargo fmt --check`, `cargo check --all-targets`, release build, and
  `git diff --check` passed;
- full Rust tests: 443/443 passed;
- selected evaluator, gene/isoform, profile, aggregation, leaderboard,
  rendering, failure-summary, and overhang-materializer tests: 50/50 passed;
- strict production clippy reports the same 82 pre-existing errors and no
  Cycle 970 implementation line.

Artifacts:

- `work/cycle944-generalization/cycle970-candidate-oracle.tsv`
- `work/cycle944-generalization/cycle970-counterfactual-append/`
- `work/cycle944-generalization/cycle970-final-verified/`
- `work/cycle944-generalization/cycle970-aggregate.tsv`
- `work/cycle944-generalization/cycle970-holdout-final/`
- `work/cycle944-generalization/cycle970-determinism/`
- `work/cycle944-generalization/cycle970-resource-ab-final/`
- `work/cycle944-generalization/cycle970-resource-ab-final2/`

## Decision and next boundary

Promote phased bridge rectangle completion in the recall-first default. The
trade gains one strict full isoform and better single-record coverage without
changing mean transcript coverage, chimeras, k-mer quality, precise output, or
holdout output. It costs one expected record, one uncontained contig, and an
observed 1.58 MB median RSS, which is acceptable on the current Pareto front.

Eleven residual case-by-truth candidates remain. Most require a foreign source;
that boundary should remain closed. The next cycle should first determine
whether the remaining source-free no-incumbent path has independent paired-end
or graph phasing, then test whether adding it can improve strict-full recall
without worsening chimeric rate or broad holdouts.
