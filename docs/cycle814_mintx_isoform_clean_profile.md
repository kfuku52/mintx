# Cycle814: MinTx isoform-clean comparison profile

## Change

Cycle814 adds a direct compare profile:

```text
mintx_isoform_clean
```

It is a MinTx direct assembler alias that keeps the current `mintx` command
shape but forces the component preset to `default`. The normal `mintx` profile
still uses the recall-oriented `degraded-recall-full-chase-noisy` preset, and
`mintx_precise` still uses `degraded-recall`.

The goal is not to replace the risky/high-recall profile. It is to keep a
cleaner gene/isoform benchmark row in every external comparison, because the
noisy profile can be a poor fit for shared-exon isoform simulations even when
the gene-grouping layer itself is correct.

## Diagnosis

Cycle813 showed `mintx_current` with perfect gene grouping but low full recovery
and high chimeric rate on the small isoform benchmark. Stage diagnostics showed
the problem was already present in the primary component output, not introduced
by read extension or post-regrouping.

Primary-setting probe:

| cycle | setting | records | full+contained | partial/full | mean cov | k-mer precision | chimeric | uncontained | gene purity | gene split | isoform recall | complete multi-iso gene |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle814 | m2 noisy | 35 | 0.125000 | 0.750000 | 0.530775 | 0.952334 | 0.342857 | 12 | 1.000000 | 0.000000 | 0.875000 | 0.625000 |
| Cycle814 | m4 noisy | 35 | 0.125000 | 0.750000 | 0.530775 | 0.952334 | 0.342857 | 12 | 1.000000 | 0.000000 | 0.875000 | 0.625000 |
| Cycle814 | m4 default preset | 39 | 0.625000 | 1.000000 | 0.888412 | 1.000000 | 0.000000 | 0 | 1.000000 | 0.000000 | 1.000000 | 1.000000 |
| Cycle814 | m4 degraded | 44 | 0.458333 | 0.958333 | 0.733552 | 0.979196 | 0.204545 | 9 | 1.000000 | 0.000000 | 0.958333 | 0.875000 |
| Cycle814 | m4 full-chase | 47 | 0.375000 | 0.875000 | 0.698491 | 0.950312 | 0.319149 | 15 | 1.000000 | 0.000000 | 0.958333 | 0.875000 |

Read-extension wrapper check:

| cycle | setting | records | full+contained | partial/full | mean cov | k-mer precision | chimeric | uncontained | gene purity | gene split | isoform recall | complete multi-iso gene |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle814 | default readext | 39 | 0.625000 | 1.000000 | 0.888730 | 1.000000 | 0.000000 | 0 | 1.000000 | 0.000000 | 1.000000 | 1.000000 |
| Cycle814 | default no-readext | 39 | 0.625000 | 1.000000 | 0.888412 | 1.000000 | 0.000000 | 0 | 1.000000 | 0.000000 | 1.000000 | 1.000000 |

## Parser-aware leaderboard

Dataset:

```text
work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa
```

Cycle814 reruns `mintx` and `mintx_isoform_clean` through `bench/compare.py`
and combines them with the existing parser-aware external tool rows.

| cycle | tool | complete multi-iso gene | rank | gene purity | gene merge | truth gene split | same-gene pair recall | isoform recall | full+contained | chimeric | seconds | peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle814 | trinity | 1.000000 | 1 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1.000000 | 1.000000 | 0.000000 | 44.818 | 659079168 |
| Cycle814 | mintx_isoform_clean | 0.750000 | 2 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.916667 | 1.000000 | 0.000000 | 0.105 | 10801152 |
| Cycle814 | translig | 0.625000 | 3 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.875000 | 0.875000 | 0.000000 | 0.840 | 31129600 |
| Cycle814 | mintx | 0.375000 | 4 | 1.000000 | 0.000000 | 0.500000 | 0.809160 | 0.791667 | 0.125000 | 0.000000 | 0.090 | 10858496 |
| Cycle814 | rnaspades | 0.000000 | 5 | 1.000000 | 0.000000 | 0.500000 | 0.000000 | 0.500000 | 0.500000 | 0.000000 | 1.510 | 80494592 |
| Cycle814 | rnabloom | 0.000000 | 5 | 0.333333 | 0.666667 | 0.625000 | 0.583333 | 1.000000 | 0.875000 | 0.041667 | 5.280 | 892608512 |

Outputs:

```text
work/cycle814_mintx_isoform_clean_compare/summary.tsv
work/cycle814_mintx_isoform_clean_compare/cycle814_parser_aware_gene_isoform_summary.tsv
work/cycle814_mintx_isoform_clean_compare/cycle814_parser_aware_gene_isoform_leaderboard.tsv
```

## Interpretation

`mintx_isoform_clean` is a clear improvement over the noisy MinTx profile on
this gene/isoform benchmark: full+contained rises to 1.0, chimeric and
uncontained records stay at 0, and gene purity/merge/split remain perfect.

This still is not SOTA completion. Trinity remains ahead on complete
multi-isoform gene recall. The remaining difference is partly biological and
partly evaluator-facing: MinTx has full sequence recovery in this comparison,
but the current gene/isoform evaluator assigns each output record to one best
truth transcript, so shared-exon multi-isoform records can leave two genes
incomplete under the classification metric. A future cycle should either reduce
that overcall/fragmentation or add a secondary full-interval-aware isoform
classification metric.

## Verification

```text
python3 -m unittest bench.test_compare_mintx_profiles
python3 -m py_compile bench/compare.py bench/test_compare_mintx_profiles.py
python3 bench/compare.py \
  --tools mintx,mintx_isoform_clean \
  --truth work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa \
  --left work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --right work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --outdir work/cycle814_mintx_isoform_clean_compare \
  --mintx-bin target/release/mintx --threads 2 --min-len 80 --eval-k 25
```
