# Native rnaSPAdes development quality comparison

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

The fixed-image rnaSPAdes 4.3.0 1M warmup and full native Linux evaluation
completed successfully. Its evaluation signature exactly matches the native
MinTx control and extension-1024 evaluations:
`64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a`.
Reference recovery, read remapping and chimera metrics were all enabled.

| Metric | MinTx control | MinTx extension 1024 | rnaSPAdes 4.3.0 |
| --- | ---: | ---: | ---: |
| Expressed bidirectional 90% recovered | 462 / 19,691 | 462 / 19,691 | 610 / 19,691 |
| All-reference bidirectional 90% recovered | 582 / 48,359 | 582 / 48,359 | 776 / 48,359 |
| Chimera candidates | 77 / 66,674 | 77 / 66,676 | 4 / 26,679 |
| Chimera candidate rate | 0.00115487 | 0.00115484 | 0.00014993 |
| Proper-pair remapping rate | 0.820618 | 0.820619 | 0.886644 |
| Both-mate explanation rate | 0.880095 | 0.880096 | 0.914645 |
| Exact-contained sequence fraction | 0.06758257 | 0.06758054 | 0 |

The recent comparator leaves a scalar recovery gap of 148 expressed and 194
all-reference transcripts against this MinTx control, with fewer chimera
candidates under the same evaluator. These are net count differences, not paired
new/lost membership counts. The earlier 225 diagnostic hypotheses came from an
earlier comparator and are not silently replaced by this run. Neither comparator
sequence set is biological truth or a source of production repair paths.

The image ID was
`sha256:0b52807afdded1833fdc4a4198f2042144f78ad1aef067ec34c6fabc29c400d8`.
The image's MinTx context remains fixed refinements-v3; only the external
rnaSPAdes workload ran here. This result does not evaluate the ongoing v6
candidate. The adapter used the existing `build_specs` RNAspades argv with
`-t 8 -m 6` and container CPU quota 8, memory 7 GiB and zero swap.

The single mechanism observation was 67.63 seconds, GNU time maximum RSS
2,472,247,296 bytes and secondary cgroup total-memory peak 2,720,530,432 bytes.
Exit status was zero, OOM event increments were zero, and the owned container was
removed after its daemon state was recorded. These values describe one warmup
that could overlap root compilation. No resource comparison medians were
generated, and no resource superiority conclusion follows from them.

Inspectable artifacts:

- `work/sota-20261002/linux-bench/native-rnaspades-quality-comparison.json`
  preserves all three quality rows, signatures, artifact hashes and scope.
- `work/sota-20261002/linux-bench/runs/20261002T113218Z-v3-7f2b3f1b59c8/execution.json`
  records exact Docker/native commands, status and inner observations.
- The same root's `assemblies/rnaspades.fa` has SHA-256
  `a0684c2654b388d4c4399dac3f7f90e0a56a94bfad6405bc7f994ed6f6bb6f60`.
- Its `metrics/assembly_quality.tsv`, `evaluation_inputs.json` and
  `rnaspades.chimera_candidates.tsv` provide full metric and candidate evidence.
- Native MinTx comparison inputs/results are in
  `work/sota-20261002/extension1024-1m-linux-quality`.

The [adapter protocol](linux_rnaseq_benchmark_adapter.md) defines the primary
GNU time RSS metric and separate cgroup total-memory observation. The adapter's
25 affected tests and synthetic native Docker fixture pass. Other external
assembler workloads remain unrun by this adapter. Comparable three-repeat
resource measurements require a final explicit candidate profile and a quiet
CPU slot. BUSCO and a frozen independently eligible holdout panel are still
required for the full claim; no holdout raw library body has been downloaded.
