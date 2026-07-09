# Cycle816: Two-seed multi-hit gene/isoform leaderboard

## Change

Cycle816 broadens the Cycle815 multi-hit gene/isoform evidence check from one
small isoform benchmark to two existing simulation conditions:

- `seed773`
- `seed7`

External assembler FASTA files are reused from existing comparison runs and
re-evaluated with the current parser-aware multi-hit evaluator. MinTx
`mintx_isoform_clean` is run for seed7 and combined with the Cycle814 seed773
run.

No MinTx assembly code changes in this cycle. The implementation progress is
the broader reproducible validation table using the new evaluator/leaderboard
path.

## Outputs

```text
work/cycle816_seed7_mintx_isoform_clean/summary.tsv
work/cycle816_two_seed_multi_hit_leaderboard/cycle816_two_seed_summary.tsv
work/cycle816_two_seed_multi_hit_leaderboard/cycle816_two_seed_multi_hit_leaderboard.tsv
```

## Cycle-numbered comparison

Primary rank:
`eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall`.

| cycle | tool | groups | multi-hit complete multi-iso | rank | multi-hit purity | multi-hit merge | multi-hit split | multi-hit isoform recall | best-hit complete multi-iso | full+contained | chimeric | seconds | peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle816 | mintx_isoform_clean | 2 | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.687500 | 1.000000 | 0.000000 | 0.1055 | 10848256 |
| Cycle816 | trinity | 2 | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1.000000 | 1.000000 | 0.000000 | 44.905 | 659095552 |
| Cycle816 | translig | 2 | 0.875000 | 3 | 1.000000 | 0.000000 | 0.000000 | 0.958333 | 0.687500 | 0.916667 | 0.043478 | 0.698 | 30769152 |
| Cycle816 | rnaspades | 2 | 0.000000 | 4 | 1.000000 | 0.000000 | 0.687500 | 0.666667 | 0.000000 | 0.583333 | 0.066667 | 1.487 | 82034688 |
| Cycle816 | rnabloom | 2 | 0.000000 | 4 | 0.166667 | 0.833333 | 0.562500 | 1.000000 | 0.000000 | 0.875000 | 0.043478 | 5.476 | 881729536 |

## Interpretation

Across these two local isoform simulations, `mintx_isoform_clean` matches
Trinity on the parser-aware multi-hit gene/isoform criteria:

- complete multi-isoform gene recall: 1.0
- output gene-group purity: 1.0
- output gene-group merge rate: 0.0
- truth-gene split rate: 0.0
- multi-hit isoform recall: 1.0
- full+contained recall: 1.0
- chimeric rate: 0.0

It does this while remaining much faster and lower-RSS than Trinity in these
runs. Compared with RNA-Bloom and rnaSPAdes, it also has cleaner gene grouping
and higher full+contained recovery.

This is a stronger SOTA-shaped result than Cycle815, but it is still not enough
to close the thread goal. The evidence is limited to two small local simulated
conditions. The next cycle should broaden the same leaderboard to larger
synthetic shared-exon panels and then public-data proxy panels.

## Verification

```text
python3 bench/compare.py \
  --left work/cycle775_gene_isoform_split_sota/seed7_data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/seed7_data/isoform_2.fq \
  --truth work/cycle775_gene_isoform_split_sota/seed7_data/isoform.transcripts.fa \
  --outdir work/cycle816_seed7_mintx_isoform_clean \
  --tools mintx_isoform_clean \
  --mintx-bin target/release/mintx \
  --threads 2 --min-len 80 --eval-k 25
python3 bench/summarize_tool_leaderboard.py \
  --summary work/cycle816_two_seed_multi_hit_leaderboard/cycle816_two_seed_summary.tsv \
  --out work/cycle816_two_seed_multi_hit_leaderboard/cycle816_two_seed_multi_hit_leaderboard.tsv \
  --quality-metric eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall \
  --group-column dataset
```
