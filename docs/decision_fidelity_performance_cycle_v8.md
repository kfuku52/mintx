# Decision Fidelity Performance Cycle v8

## Outcome

This cycle implemented a truth-free quantifiability diagnostic for proposed
singleton two-anchor completions. No proposal rule was accepted into the
production FASTA path. A paired-fragment-only gate produced a convincing false
positive in degraded seed 2: it predicted five new unique fragment credits and
no loss of existing unique credits, but promoting that candidate reduced Switch
AUPRC from 0.868889 to 0.858205. Adding the single-read equivalence view exposed
the failure before promotion: the proposal created eight unique read credits but
shadowed 21 existing unique read credits.

The final implementation therefore writes proposal and equivalence-class
evidence only when the candidate diagnostic is requested. Normal assembly does
not construct proposals, rescore reads, or alter output. The production result
remains v7, including its accuracy and runtime measurements.

## Diagnostic design

The diagnostic first constructs a proposal only when a raw singleton-assigned
candidate has all of the following truth-free properties:

- exact left and right anchors to records in the same output gene;
- non-overlapping anchors on the singleton sequence;
- at least one internal singleton k-mer run;
- at least 25 bases of overlap at each anchor;
- novel k-mers in the joined path;
- one unique canonical joined sequence that is absent from the output catalog.

It then maps the pooled reads against the existing catalog plus all proposals
and records two complementary evidence views:

| View | Unique gain | Existing support shadowed | Ambiguous support |
|---|---|---|---|
| Proper pairs | `unique_pair_credits` | `shadowed_unique_pair_credits` | `ambiguous_pair_credits` |
| Individual reads | `single_read_unique_credits` | `single_read_shadowed_unique_credits` | `single_read_ambiguous_credits` |

`quantifiability_eligible=1` is diagnostic metadata, not a production promotion
decision. It currently requires at least two paired unique credits, no paired
shadowing or ambiguity, at least two single-read unique credits, and more
single-read unique than ambiguous credits.

## Counterfactual results

| Case / proposal | Paired unique | Paired shadowed | Single-read unique | Single-read shadowed | Switch AUPRC effect | Decision |
|---|---:|---:|---:|---:|---:|---|
| seed2 degraded, g81 | 5 | 0 | 8 | 21 | 0.868889 to 0.858205 | reject |
| seed3 degraded, g18 | 1 | 18 | not needed | not needed | known completion probe: 0.676681 to 0.675384 | reject |
| seed3 degraded, g2 | 0 | 18 | not needed | not needed | not run | reject |

The seed2 candidate increased the catalog from 419 to 420 records and added
406 bases. Gene-DE MCC and false-positive rate were unchanged. k-mer recall
rose from 0.834194 to 0.834386, k-mer precision rose by 0.0000013, and the
chimera rate moved from 0.062053 to 0.061905. Those physical-assembly gains did
not compensate for the Switch MCC reduction from 0.792406 to 0.745887 or the
Switch AUPRC reduction above. This is direct evidence that physical completion
and downstream decision fidelity are different objectives.

Across the five degraded development cases, seeds 1, 4, and 5 produced no
structurally eligible proposal. Seed 2 produced the paired-only false positive,
and seed 3 produced two proposals rejected by paired shadowing. Under the final
pair-plus-single-read diagnostic, none is eligible for production promotion.

## Safety and validation

- Proposal construction and equivalence rescoring execute only when
  `--component-spanning-candidates-out` is supplied.
- The current release build's seed2 degraded FASTA is byte-identical to the v7
  FASTA (SHA-256
  `4e6f0e85b0edc861bb5984ebf082d29e1632681daf1960eee5262069056e71e8`).
- The seed3 negative proposals also leave normal output unchanged.
- `cargo fmt --check`, `cargo check --all-targets`, `git diff --check`, and all
  496 Rust tests pass.

## Interpretation and next boundary

Exact pooled-read equivalence classes are useful as a conservative rejection
filter, but they are not a sufficient acceptance model for Salmon. Salmon uses
sample-specific fragment evidence, quasi-mapping and probabilistic abundance
estimation; a pooled exact-placement score cannot guarantee the direction of a
Switch AUPRC change.

The next accuracy experiment should therefore be condition-aware and operate
before a proposal is committed to the catalog. For each proposal, quantify the
existing and augmented catalogs per sample, compare within-gene allocation
stability across biological replicates, and accept only candidates that add
replicate-consistent isoform-specific evidence without stealing support from an
existing transcript. Any learned threshold must be frozen on this development
panel and evaluated on a sealed holdout before a performance or SOTA claim.

## Artifacts

- `work/phase4-quantifiability-degraded-panel/`
- `work/phase4-quantifiability-diagnostic-v7/seed3_degraded/candidates.fa`
- `work/phase5-single-read-quantifiability/seed2_degraded/candidates.fa`
- `work/decision-fidelity-v8-quantifiability-seed2/`
- `work/decision-fidelity-v8-quantifiability-seed3/`
- `work/phase6-current-release-noop/`
