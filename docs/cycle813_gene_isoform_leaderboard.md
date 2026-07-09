# Cycle813: Parser-aware gene/isoform leaderboard

## Change

Cycle813 adds parser-aware gene/isoform metrics to the default tool
leaderboard. `bench/summarize_tool_leaderboard.py` now summarizes and ranks:

- called truth gene/transcript recall
- output gene-group purity
- output gene-group merge rate
- truth-gene split rate
- same-output-gene pair precision
- same-truth-gene pair recall
- truth-transcript overcall rate
- complete multi-isoform gene recall
- mean best isoform fraction

The leaderboard also keeps full+contained and path-full metrics as secondary
columns even when the requested primary quality metric is a gene/isoform metric.
This lets us rank by gene/isoform classification without losing the transcript
reconstruction context.

## Validation

Inputs:

```text
work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa
work/cycle775_gene_isoform_split_sota/data/isoform_1.fq
work/cycle775_gene_isoform_split_sota/data/isoform_2.fq
```

External tool assemblies were reused from the existing Cycle780 comparison and
re-evaluated with the Cycle812 parser-aware ID evaluator. MinTx was rerun with
the current read-extension plus post-regroup pipeline.

Outputs:

```text
work/cycle813_gene_isoform_leaderboard/cycle813_parser_aware_gene_isoform_summary.tsv
work/cycle813_gene_isoform_leaderboard/cycle813_parser_aware_gene_isoform_leaderboard.tsv
```

## Cycle-numbered comparison

Primary rank: `eval_gene_isoform_multi_isoform_gene_complete_call_recall`.

| cycle | tool | complete multi-iso gene | rank | gene purity | gene merge | truth gene split | same-gene pair recall | isoform recall | full+contained | chimeric |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle813 | trinity | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1.000000 | 1.000000 | 0.000000 |
| Cycle813 | translig | 0.625000 | 2 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.875000 | 0.875000 | 0.000000 |
| Cycle813 | mintx_current | 0.625000 | 2 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.875000 | 0.125000 | 0.342857 |
| Cycle813 | rnaspades | 0.000000 | 4 | 1.000000 | 0.000000 | 0.500000 | 0.000000 | 0.500000 | 0.500000 | 0.000000 |
| Cycle813 | rnabloom | 0.000000 | 4 | 0.333333 | 0.666667 | 0.625000 | 0.583333 | 1.000000 | 0.875000 | 0.041667 |

## Interpretation

This cycle improves measurement, not MinTx assembly output. The parser-aware
leaderboard shows that MinTx's current ID grouping layer is competitive on this
small isoform benchmark: it has perfect gene purity, no detected gene merges,
no truth-gene split, and perfect same-gene pair recall.

The remaining gap is not gene grouping on this benchmark. Trinity still wins
complete multi-isoform gene recovery, and MinTx's current read-extension wrapper
row has much lower full+contained recall plus high chimeric rate. The next
implementation cycle should therefore return to sequence-level recovery and
chimera suppression, using the parser-aware leaderboard as the guardrail.

RNA-Bloom illustrates why this parser-aware view matters: its `rb_E` grouping
reduces apparent splitting compared with record fallback, but also exposes
merged output gene groups. That is the kind of tradeoff the previous record-only
evaluation hid.

## Verification

```text
python3 -m unittest bench.test_summarize_tool_leaderboard bench.test_evaluate_gene_isoform_calls
python3 -m py_compile bench/summarize_tool_leaderboard.py bench/test_summarize_tool_leaderboard.py
python3 bench/summarize_tool_leaderboard.py \
  --summary work/cycle813_gene_isoform_leaderboard/cycle813_parser_aware_gene_isoform_summary.tsv \
  --out work/cycle813_gene_isoform_leaderboard/cycle813_parser_aware_gene_isoform_leaderboard.tsv \
  --quality-metric eval_gene_isoform_multi_isoform_gene_complete_call_recall \
  --group-column dataset
```
