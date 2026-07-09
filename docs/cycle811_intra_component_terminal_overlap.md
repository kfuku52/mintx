# Cycle811: Intra-component terminal-overlap regrouping

## Change

Cycle811 adds a narrow same-component regrouping gate to the post-extension
MinTx ID relabeling pass:

```text
--intra-component-terminal-overlap-bases
--post-regroup-intra-component-terminal-overlap-bases
```

The wrapper default is `80` bases. Other post-regroup evidence remains scoped to
cross-component groups by default. This avoids the all-scope failure mode where
weak same-component sequence links can reshuffle gene calls and increase splits.

The idea is borrowed from transcript graph assemblers that use path continuity
inside a component, but MinTx applies it only to exact terminal suffix/prefix
overlaps long enough to look like a split path fragment rather than a short
shared exon or repeat.

## Residual Split Diagnosis

Cycle810 left one s3 residual split:

| cycle | panel | seed | truth gene | called truth transcripts | output gene groups | shared seeds | shared seed fraction | terminal overlap |
|---|---|---:|---|---:|---:|---:|---:|---:|
| Cycle810 | skew64_s3 | 13 | g5 | 3 | 2 | 65 | 0.560345 | 89 |

The split was within a component, so the existing `cross-component-only`
post-regroup pass deliberately ignored it. A broad `--component-scope all`
probe was rejected: it kept merge rate at 0, but worsened combined s3 split from
0.009259 to 0.018519 and reduced same-gene pair recall.

## Cycle-numbered comparison

Main panel:

| cycle | panel | runs | records | full+contained | partial/full | mean cov | k-mer recall | k-mer precision | chimeric | uncontained | output gene groups | min purity | max merge | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall | terminal-pair links | intra-component overlap links |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle809 | degraded_s6 + uniform_s6 | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | n/a | n/a | 0.483355 | 519 | 144 | 1.000000 | 0.000000 | 0.000000 | 0.849537 | 0.618056 | 1.000000 | n/a | n/a |
| Cycle811 | degraded_s6 + uniform_s6 | 12 | 1040 | 0.048611 | 0.918981 | 0.467521 | 0.779870 | 0.896395 | 0.483355 | 519 | 144 | 1.000000 | 0.000000 | 0.000000 | 0.849537 | 0.618056 | 1.000000 | 28 | 0 |

s3 validation panel:

| cycle | panel | runs | records | full+contained | partial/full | mean cov | k-mer recall | k-mer precision | chimeric | uncontained | output gene groups | min purity | max merge | truth gene split | isoform recall | complete multi-iso gene | same-gene pair recall | terminal-pair links | intra-component overlap links |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle810 | degraded_s3 + uniform_s3 + skew64_s3 | 9 | 806 | 0.083333 | 0.901235 | 0.480189 | 0.793460 | 0.887129 | 0.530235 | 433 | 109 | 1.000000 | 0.000000 | 0.009259 | 0.851852 | 0.611111 | 0.998316 | 27 | 0 |
| Cycle811 | degraded_s3 + uniform_s3 + skew64_s3 | 9 | 806 | 0.083333 | 0.901235 | 0.480189 | 0.793460 | 0.887129 | 0.530235 | 433 | 108 | 1.000000 | 0.000000 | 0.000000 | 0.851852 | 0.611111 | 1.000000 | 27 | 1 |

Cycle811 per-panel s3 breakdown:

| cycle | panel | runs | output gene groups | min purity | max merge | truth gene split | same-gene pair recall | intra-component overlap links |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Cycle811 | degraded_s3 | 3 | 36 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0 |
| Cycle811 | uniform_s3 | 3 | 36 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0 |
| Cycle811 | skew64_s3 | 3 | 36 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1 |
| Cycle811 | combined_s3 | 9 | 108 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1 |

## Interpretation

Cycle811 improves gene/isoform classification on the s3 validation panel without
changing assembly sequence metrics. The one accepted same-component terminal
overlap removes the residual split found in Cycle810, while main12 behavior is
unchanged and no validation merge appears.

This does not solve the larger full-recall/chimeric tradeoff. It tightens the
gene/isoform labeling layer so the next sequence-level recovery experiments can
be judged with less residual ID-splitting noise.

## Verification

```text
python3 -m unittest bench/test_relabel_mintx_cross_component_gene_groups.py
python3 -m py_compile bench/relabel_mintx_cross_component_gene_groups.py bench/run_mintx_readext.py bench/aggregate_gene_isoform_panel.py bench/summarize_gene_isoform_splits.py
python3 bench/run_mintx_readext.py ... --post-regroup-intra-component-terminal-overlap-bases 80
python3 bench/aggregate_gene_isoform_panel.py ...
```
