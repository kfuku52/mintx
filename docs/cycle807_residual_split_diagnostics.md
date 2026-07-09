# Cycle807: Residual split diagnostics and orphan-terminal probe

## Change

Cycle807 adds a reusable residual split summarizer:

```text
bench/summarize_gene_isoform_splits.py
```

The script aggregates `evaluate_gene_isoform_calls.py` split diagnostics across
many runs and writes:

- residual split count by panel
- called-truth-transcript count bins
- best-group-fraction bins
- inter-group evidence bins
- panel/truth-gene recurrence counts
- optional per-split detail TSV

## Cycle-numbered comparison

Cycle807 does not adopt a new regrouping rule. It keeps the Cycle806 defaults
because the tested orphan-terminal absorption rule introduced truth-gene merges.

| cycle | mode | runs | records | full+contained | partial/full | mean tx cov | chimeric | uncontained | output gene groups | gene purity | merge rate | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle804 | post-extension gene regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 184 | 1.000000 | 0.000000 | 0.201389 | 0.849537 | 0.604167 | 0.917501 |
| Cycle805 | relaxed post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 172 | 1.000000 | 0.000000 | 0.145833 | 0.849537 | 0.611111 | 0.949574 |
| Cycle806 | aggressive post-extension regrouping | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 167 | 1.000000 | 0.000000 | 0.118056 | 0.849537 | 0.611111 | 0.958371 |
| Cycle807 | diagnostic only; no adopted regrouping change | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.483355 | 519 | 167 | 1.000000 | 0.000000 | 0.118056 | 0.849537 | 0.611111 | 0.958371 |

## Residual split summary

Cycle806 residual split diagnostics:

```text
work/cycle807_split_diagnostics/cycle807_cycle806_residual_split_summary.tsv
work/cycle807_split_diagnostics/cycle807_cycle806_residual_splits.tsv
```

Summary:

| category | key | count |
|---|---|---:|
| all | residual_splits | 17 |
| panel | degraded_s6 | 13 |
| panel | uniform_s6 | 4 |
| called_truth_transcripts | 3 | 9 |
| called_truth_transcripts | 2 | 6 |
| called_truth_transcripts | 1 | 2 |
| evidence_bin | no_intergroup_sequence_evidence | 8 |
| evidence_bin | terminal_overlap_2_7 | 6 |
| evidence_bin | weak_shared_kmers | 3 |

## Orphan-terminal absorption probe

Probe output:

```text
work/cycle807_orphan_terminal_absorb_probe/cycle807_orphan_terminal_absorb_probe.tsv
```

The idea was to allow very short terminal overlaps only when one cross-component
group was small enough to look like an orphan fragment. This was meant to avoid
the global over-merging seen when terminal overlap was lowered to 4.

Result: not adopted. Even the best ranked settings had:

- max merge rate: 0.076923
- min purity: 0.923077
- no truth gene split improvement over Cycle806

This means residual terminal-overlap-2/7 cases are not safe to absorb using only
size and coverage guards. They need another independent signal, likely read-pair
support after extension, splice/junction-like path evidence, or a stronger
sequence-context model.

## Verification

```text
python3 -m py_compile bench/summarize_gene_isoform_splits.py
python3 bench/summarize_gene_isoform_splits.py \
  --input 'work/cycle806_post_regroup_aggressive_defaults/*_s6/seed*_aggressive/mintx_readext.gene_isoform.splits.tsv' \
  --out work/cycle807_split_diagnostics/cycle807_cycle806_residual_split_summary.tsv \
  --per-split-out work/cycle807_split_diagnostics/cycle807_cycle806_residual_splits.tsv
```
