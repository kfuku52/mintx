# Cycle787 Expanded Guarded Bridge Panel

Cycle787 expands the guarded internal-bridge replay panel beyond the original
Cycle775 seed7/seed773 pair. It also adds a panel-level quality gate so a run
can fail even when the delta guard passes, if the replay output has chimeric or
uncontained records.

## Implementation

`bench/run_internal_bridge_replay_panel.py` now reports `quality_status` and
applies panel-level quality thresholds:

- `--max-chimeric-rate`, default `0.0`
- `--max-uncontained`, default `0`

The row `status` is `pass` only when:

- the replay command exits successfully
- `guard_status` is empty or `pass`
- `quality_status` is `pass`

This matters because a no-op replay can still be unsuitable for promotion if
the underlying baseline assembly already has chimeric or uncontained records.

## Expanded Panel

Added two newly simulated Cycle775-style seeds:

- `seed11`
- `seed13`

Simulation settings match the Cycle775 isoform benchmark:

```bash
mintx simulate --model isoform --genes 8 --isoforms-per-gene 3 \
  --exons-per-gene 5 --exon-len-min 100 --exon-len-max 180 \
  --fragments 6000 --read-len 100 --frag-mean 240 \
  --expression-model geometric --expression-dynamic-range 8
```

Each new seed was assembled with `bench/run_mintx_readext.py` using
`--component-preset degraded-recall-full-chase-noisy`, then evaluated and added
to the guarded bridge panel.

Manifest:

```text
work/cycle787_gene_isoform_bridge_guard_panel/manifest.tsv
```

## Results

Quality-gated panel:

| Cycle/run | Status | Targets | Applied | Guard | Quality | Full | Full+contained | Partial/full | Chimeric | Uncontained | Isoform recall | Complete multi-iso gene | Same-gene pair recall | Full gain | Full loss |
| --- | --- | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle787 seed7 | pass | 2 | 1 | pass | pass | 0.083 | 0.083 | 0.917 | 0.000 | 0 | 0.750 | 0.250 | 0.771 | 1 | 0 |
| Cycle787 seed773 | pass | 0 | 0 | pass | pass | 0.167 | 0.167 | 1.000 | 0.000 | 0 | 0.917 | 0.625 | 0.809 | 0 | 0 |
| Cycle787 seed11 | fail | 0 | 0 | pass | fail | 0.125 | 0.125 | 0.958 | 0.049 | 2 | 0.792 | 0.000 | 0.000 | 0 | 0 |
| Cycle787 seed13 | fail | 0 | 0 | pass | fail | 0.125 | 0.125 | 1.000 | 0.022 | 1 | 1.000 | 0.000 | 0.000 | 0 | 0 |

Aggregate:

| Cycle | Runs | Passed | Failed | Targets | Applied | Full gain | Full loss | Interval worsened | Kmer worsened | Max chimeric | Total uncontained | Mean full | Mean same-gene pair recall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Cycle787 | 4 | 2 | 2 | 2 | 1 | 1 | 0 | 0 | 0 | 0.049 | 3 | 0.125 | 0.395 |

## Interpretation

The guarded bridge itself still behaves correctly on the known positive seed:
seed7 gains one full transcript with no interval/k-mer/status/full loss. But
the expanded panel shows the current path is not ready for default promotion.

The new seed11/seed13 failures are not bridge-regression failures. They have no
full-kmer internal bridge targets under the current filters. They fail because
the readext baseline already has quality and grouping issues:

- seed11: chimeric rate `0.049`, uncontained contigs `2`
- seed13: chimeric rate `0.022`, uncontained contigs `1`
- both: complete multi-isoform gene recall `0.000`
- both: same-gene pair recall `0.000`
- both: truth gene split rate `1.000`

So the next SOTA-relevant problem is broader than the one seed7 internal bridge:
MinTx needs a gene-group consolidation or grouping-stability pass that can keep
isoforms of the same truth gene together across seeds where the current output
splits them completely.

## Verification

```bash
python3 -m py_compile bench/run_internal_bridge_replay_panel.py
python3 -m unittest bench.test_run_internal_bridge_replay_panel

python3 bench/run_internal_bridge_replay_panel.py \
  --manifest work/cycle787_gene_isoform_bridge_guard_panel/manifest.tsv \
  --outdir work/cycle787_gene_isoform_bridge_guard_panel/runs_quality \
  --cycle 787 \
  --no-stop-on-failure
```

The quality-gated panel intentionally exited non-zero because two of four runs
failed the chimeric/uncontained quality gate.
