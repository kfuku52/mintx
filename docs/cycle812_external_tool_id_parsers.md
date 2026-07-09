# Cycle812: External-tool gene/isoform ID parsers

## Change

Cycle812 extends `bench/evaluate_gene_isoform_calls.py` so gene/isoform
classification is not MinTx/Trinity-only.

New parser support:

- rnaSPAdes: `*_gN_iM`
- RNA-Bloom: `rb_EN.*.M` as `rb_EN` gene-like group and `M` isoform
- TransLiG: `Graph_N_M*` as `Graph_N` gene-like group and `M` isoform

The evaluator also adds:

```text
--id-parser auto|mintx|trinity|rnaspades|rnabloom|translig|record
```

`auto` remains the default and selects from `--tool`. The explicit `record`
override keeps the old one-record-one-gene behavior available, which is useful
when auditing whether a tool's FASTA ID prefix is truly locus-like.

## Why

The previous evaluator treated rnaSPAdes, RNA-Bloom, and TransLiG as record-level
gene calls. That was too blunt for SOTA gene/isoform comparison: tools that emit
locus/graph prefixes looked artificially split, while potential over-merges in
those prefixes were invisible.

This cycle does not change MinTx assembly output. It improves the measurement
layer so future tool comparisons can distinguish:

- transcript recovery,
- gene-group purity/merge,
- truth-gene split,
- complete multi-isoform gene calls.

## Cycle-numbered parser comparison

Dataset: existing Cycle780 `run_final` external-tool outputs against
`work/cycle775_gene_isoform_split_sota/data/isoform.transcripts.fa`.

| cycle | tool | parser mode | parser | records | output gene groups | output isoforms | gene purity | gene merge | truth gene split | same-gene pair recall | complete multi-iso gene |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Cycle812 | rnaspades | record | record | 12 | 12 | 12 | 1.000000 | 0.000000 | 0.500000 | 0.000000 | 0.000000 |
| Cycle812 | rnaspades | auto | rnaspades | 12 | 12 | 12 | 1.000000 | 0.000000 | 0.500000 | 0.000000 | 0.000000 |
| Cycle812 | rnabloom | record | record | 24 | 24 | 24 | 1.000000 | 0.000000 | 1.000000 | 0.000000 | 0.000000 |
| Cycle812 | rnabloom | auto | rnabloom | 24 | 3 | 24 | 0.333333 | 0.666667 | 0.625000 | 0.583333 | 0.000000 |
| Cycle812 | translig | record | record | 21 | 21 | 21 | 1.000000 | 0.000000 | 1.000000 | 0.000000 | 0.000000 |
| Cycle812 | translig | auto | translig | 21 | 8 | 21 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 0.625000 |
| Cycle812 | trinity | record | record | 24 | 24 | 24 | 1.000000 | 0.000000 | 1.000000 | 0.000000 | 0.000000 |
| Cycle812 | trinity | auto | trinity | 24 | 8 | 24 | 1.000000 | 0.000000 | 0.000000 | 1.000000 | 1.000000 |

Output:

```text
work/cycle812_external_tool_id_parser_eval/cycle812_external_tool_id_parser_comparison.tsv
```

## Interpretation

TransLiG and Trinity show the expected effect: record fallback makes every
isoform a separate gene call, while parser-aware evaluation recovers the
gene-like grouping and exposes complete multi-isoform gene performance.

RNA-Bloom changes in both directions. The `rb_E` grouping reduces truth-gene
split compared with record fallback, but it also exposes merged gene groups.
That is useful as a measurement, not a claim that `rb_E` is always a true gene.
Future leaderboards can use `--id-parser record` for sensitivity checks.

rnaSPAdes already emitted one isoform per `_g` group in this small run, so the
metrics do not change here; the parser is still now recognized explicitly.

## Verification

```text
python3 -m unittest bench.test_evaluate_gene_isoform_calls
python3 -m py_compile bench/evaluate_gene_isoform_calls.py bench/test_evaluate_gene_isoform_calls.py
python3 bench/evaluate_gene_isoform_calls.py --tool rnabloom --id-parser record ...
python3 bench/evaluate_gene_isoform_calls.py --tool rnabloom --id-parser auto ...
```
