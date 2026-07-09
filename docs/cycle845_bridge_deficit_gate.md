# Cycle845 bridge-deficit target gate

Cycle845 turns the Cycle844 bridge-need signal into a materializer option.
`bench/materialize_read_bridge_patches.py` can now restrict scan-all bridge
promotion to an output-gene allowlist:

```bash
--target-gene-allowlist <tsv-or-list>
--target-gene-allowlist-positive-column near_below_target_count
```

This lets the read-bridge materializer scan only output genes with a baseline
coverage-hit deficit, instead of every output gene. The pattern is similar to
path assemblers that first identify unresolved transcript graph regions and
then spend ambiguous path reconstruction budget only there.

## Result

The gate preserves the Cycle840 recall gain while cutting many patch records.

| cycle | dataset | profile | patch records | assembly records | cov-hit transcript recall | cov-hit multi-iso complete | cov-hit merge rate | cov-hit split rate |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 817 | seed773 | mintx_isoform_clean baseline | 0 | 53 | 0.7083 | 0.5000 | 0.0000 | 0.0000 |
| 840 | seed773 | ungated scan-all bridge | 18 | 71 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |
| 845 | seed773 | coverage-deficit gated bridge | 8 | 61 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |
| 817 | seed7 | mintx_isoform_clean baseline | 0 | 54 | 0.8750 | 0.7500 | 0.0000 | 0.0000 |
| 840 | seed7 | ungated scan-all bridge | 19 | 73 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |
| 845 | seed7 | coverage-deficit gated bridge | 4 | 58 | 1.0000 | 1.0000 | 0.0000 | 0.0000 |

The gate targeted:

| cycle | dataset | target rows | target genes | skipped genes | patch records |
|---:|---|---:|---:|---:|---:|
| 845 | seed773 | 8 | 4 | 4 | 8 |
| 845 | seed7 | 8 | 2 | 6 | 4 |

## Interpretation

Cycle843 showed candidate-local features could not separate essential from
non-essential patches. Cycle844 showed the useful signal is a gene-level
pre-patch coverage deficit. Cycle845 confirms that signal is not merely
descriptive: using it as a gate keeps the full coverage-hit gene/isoform recall
gain while substantially reducing output records.

This is the most promising route so far for improving gene/isoform SOTA without
inflating noisy isoform calls:

1. compute or approximate output-gene coverage deficit before bridge promotion;
2. scan bridge candidates only in deficit genes;
3. keep flank/mate support gates for individual bridge safety.

The next cycle should move this from benchmark-only replay toward MinTx-native
selection, or build a truth-free in-pipeline proxy for the same deficit signal.

## Commands

```bash
python3 -m unittest \
  bench.test_materialize_read_bridge_patches \
  bench.test_summarize_bridge_need_features \
  bench.test_summarize_patch_leave_one_out_genes

python3 -m py_compile \
  bench/materialize_read_bridge_patches.py \
  bench/summarize_bridge_need_features.py \
  bench/summarize_patch_leave_one_out_genes.py

mkdir -p work/cycle845_bridge_deficit_gate

python3 bench/materialize_read_bridge_patches.py \
  --assembly work/cycle814_mintx_isoform_clean_compare/mintx_isoform_clean.fa \
  --scan-all-output-genes \
  --target-gene-allowlist work/cycle844_bridge_need_features/seed773.baseline_bridge_need_features.tsv \
  --target-gene-allowlist-positive-column near_below_target_count \
  --reads work/cycle775_gene_isoform_split_sota/data/isoform_1.fq \
  --reads work/cycle775_gene_isoform_split_sota/data/isoform_2.fq \
  --out work/cycle845_bridge_deficit_gate/seed773.deficit_gate.fa \
  --summary-out work/cycle845_bridge_deficit_gate/seed773.deficit_gate.summary.tsv \
  --candidate-out work/cycle845_bridge_deficit_gate/seed773.deficit_gate.candidates.tsv \
  --gene-summary-out work/cycle845_bridge_deficit_gate/seed773.deficit_gate.gene_summary.tsv \
  -k 25 --min-anchor-kmers 2 --min-support 3 \
  --min-novel-kmers 20 --min-unique-novel-kmers 20 \
  --min-window-flank-anchor-kmers 1 \
  --min-window-flank-union-sides 2 \
  --min-window-flank-side-support 5 \
  --rescue-window-flank-side-support 3 \
  --rescue-window-flank-pair-mate-support 10 \
  --candidate-multiplier 1 --collapse-overlap-bases 24 \
  --max-candidates-per-gene 16

python3 bench/materialize_read_bridge_patches.py \
  --assembly work/cycle816_seed7_mintx_isoform_clean/mintx_isoform_clean.fa \
  --scan-all-output-genes \
  --target-gene-allowlist work/cycle844_bridge_need_features/seed7.baseline_bridge_need_features.tsv \
  --target-gene-allowlist-positive-column near_below_target_count \
  --reads work/cycle775_gene_isoform_split_sota/seed7_data/isoform_1.fq \
  --reads work/cycle775_gene_isoform_split_sota/seed7_data/isoform_2.fq \
  --out work/cycle845_bridge_deficit_gate/seed7.deficit_gate.fa \
  --summary-out work/cycle845_bridge_deficit_gate/seed7.deficit_gate.summary.tsv \
  --candidate-out work/cycle845_bridge_deficit_gate/seed7.deficit_gate.candidates.tsv \
  --gene-summary-out work/cycle845_bridge_deficit_gate/seed7.deficit_gate.gene_summary.tsv \
  -k 25 --min-anchor-kmers 2 --min-support 3 \
  --min-novel-kmers 20 --min-unique-novel-kmers 20 \
  --min-window-flank-anchor-kmers 1 \
  --min-window-flank-union-sides 2 \
  --min-window-flank-side-support 5 \
  --rescue-window-flank-side-support 3 \
  --rescue-window-flank-pair-mate-support 10 \
  --candidate-multiplier 1 --collapse-overlap-bases 24 \
  --max-candidates-per-gene 16
```
