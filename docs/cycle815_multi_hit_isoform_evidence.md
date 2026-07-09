# Cycle815: Multi-hit isoform evidence metrics

## Change

Cycle815 adds secondary multi-hit isoform evidence metrics to
`bench/evaluate_gene_isoform_calls.py`.

The existing gene/isoform metrics still use one best truth transcript per output
record. The new `multi_hit_*` metrics also count every truth transcript whose
k-mers explain nearly all of an output record:

```text
--multi-hit-min-record-kmer-fraction 0.95
```

This captures a common transcript-graph situation: a shared path fragment can
support multiple isoforms from the same locus. Trinity/Butterfly-style output
often represents those paths explicitly; MinTx can emit the supporting fragments
inside the correct gene group while the old one-best-hit evaluator credited only
one isoform.

The compare summary and leaderboard now carry the new metrics:

- `eval_gene_isoform_multi_hit_called_truth_transcript_recall`
- `eval_gene_isoform_multi_hit_output_gene_group_purity`
- `eval_gene_isoform_multi_hit_output_gene_group_merge_rate`
- `eval_gene_isoform_multi_hit_truth_gene_split_rate`
- `eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall`
- `eval_gene_isoform_multi_hit_multi_isoform_gene_mean_best_isoform_fraction`

## Cycle-numbered comparison

Dataset:

```text
work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa
```

Primary rank:
`eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall`.

| cycle | tool | multi-hit complete multi-iso | rank | multi-hit purity | multi-hit merge | multi-hit split | multi-hit isoform recall | best-hit complete multi-iso | full+contained | chimeric | seconds | peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle815 | mintx | 1.000000 | 1 | 1.000000 | 0.000000 | 0.500000 | 1.000000 | 0.375000 | 0.125000 | 0.000000 | 0.090 | 10858496 |
| Cycle815 | mintx_isoform_clean | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.750000 | 1.000000 | 0.000000 | 0.105 | 10801152 |
| Cycle815 | trinity | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1.000000 | 1.000000 | 0.000000 | 44.818 | 659079168 |
| Cycle815 | translig | 0.875000 | 4 | 1.000000 | 0.000000 | 0.000000 | 0.958333 | 0.625000 | 0.875000 | 0.000000 | 0.840 | 31129600 |
| Cycle815 | rnaspades | 0.000000 | 5 | 1.000000 | 0.000000 | 0.500000 | 0.625000 | 0.000000 | 0.500000 | 0.000000 | 1.510 | 80494592 |
| Cycle815 | rnabloom | 0.000000 | 5 | 0.000000 | 1.000000 | 0.500000 | 1.000000 | 0.000000 | 0.875000 | 0.041667 | 5.280 | 892608512 |

Outputs:

```text
work/cycle815_multi_hit_isoform_eval/cycle815_parser_aware_gene_isoform_summary.tsv
work/cycle815_multi_hit_isoform_eval/cycle815_multi_hit_gene_isoform_leaderboard.tsv
```

## Interpretation

The new metric explains the Cycle814 discrepancy. `mintx_isoform_clean` already
recovers the sequence-level evidence needed for all multi-isoform genes:
multi-hit complete multi-isoform recall is 1.0, with purity 1.0, merge 0.0,
split 0.0, full+contained 1.0, and chimeric 0.0. On this small shared-exon
benchmark it now matches Trinity's clean multi-hit gene/isoform evidence while
being much faster and lower-memory.

The noisy `mintx` row also has multi-hit complete recall 1.0, but it is not a
SOTA candidate here because it still has multi-hit truth-gene split 0.5 and
full+contained recall 0.125.

This does not prove the thread goal is complete. The claim is limited to this
small local isoform benchmark. The next cycle should broaden the parser-aware
multi-hit leaderboard to the larger synthetic and public panels before treating
this as SOTA-level evidence.

## Verification

```text
python3 -m unittest bench.test_evaluate_gene_isoform_calls bench.test_summarize_tool_leaderboard bench.test_compare_mintx_profiles
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/compare.py bench/summarize_tool_leaderboard.py
python3 bench/evaluate_gene_isoform_calls.py \
  --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --tool mintx_isoform_clean \
  --out work/cycle815_multi_hit_isoform_eval/mintx_isoform_clean.gene_isoform_eval.tsv
```
