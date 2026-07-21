# MinTx product-default decision-fidelity rebaseline

Date: 2026-07-17 (Asia/Tokyo)

## Conclusion

Improving MinTx is feasible, but meeting the quality and 2x end-to-end speed
gates at the same time is a high-difficulty target.

The product-default `continuous-full` profile is much closer to the external
quality frontier than the previous benchmark suggested. The old runner forced
`min-count=2` and evaluated the legacy `unitigs` output. The corrected product
baseline uses `continuous-full`, requested `min-count=4`, and the product noisy
component preset.

The remaining problem is now narrow enough to act on:

- quality is close on Gene-DE but still short on isoform-switch;
- high-error reads dominate the remaining scientific gap;
- 93.8% of MinTx assembly time is inside the `continuous-full` phase;
- the `precise` profile already reaches the required runtime envelope, showing
  that the target is architecturally plausible if noisy chase becomes selective.

## Corrected aggregate results

All values are means over 25 paired synthetic cases. End-to-end time includes
assembly, Salmon indexing, six Salmon quantifications, and DESeq2.

| tool/profile | Gene-DE MCC | switch AUPRC | Gene-DE FPR | end-to-end s | k-mer recall | mapped % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MinTx product `continuous-full` | 0.887 | 0.773 | 0.0052 | 21.43 | 0.794 | 74.36 |
| MinTx matched `unitigs` | 0.860 | 0.550 | 0.0036 | 6.94 | 0.618 | 58.83 |
| MinTx `precise` | 0.856 | 0.689 | 0.0057 | 9.39 | 0.645 | 61.22 |
| rnaSPAdes | 0.914 | 0.431 | 0.0094 | 16.78 | 0.869 | 99.91 |
| RNA-Bloom | 0.920 | 0.916 | 0.0068 | 21.84 | 0.869 | 99.79 |
| TransLiG | 0.924 | 0.908 | 0.0062 | 19.01 | 0.882 | 99.83 |
| Trinity | 0.928 | 0.929 | 0.0052 | 821.86 | 0.909 | 99.97 |

Against matched unitigs, product `continuous-full` gains 0.026 MCC and 0.223
switch AUPRC but adds 14.49 seconds end to end. Against TransLiG it is 0.037
lower on MCC, 0.136 lower on switch AUPRC, and 2.42 seconds slower. It already
beats rnaSPAdes by 0.341 switch AUPRC, but trails it by 0.027 MCC and 4.65
seconds.

The predeclared gates remain failed:

- Gene-DE noninferiority requires MCC at least 0.908; observed 0.887.
- Switch noninferiority requires AUPRC at least 0.879; observed 0.773.
- The quality-frontier speed gate requires at least 2x versus TransLiG;
  observed 0.887x.
- The FPR guardrail passes.

## Why the old result was misleading

The explicit `min-count=2` sensitivity run gave MinTx product MCC 0.621 and
switch AUPRC 0.505. Restoring the product request of 4 raises those metrics by
0.266 and 0.267 respectively, raises k-mer recall from 0.566 to 0.794, and
raises Salmon mapping from 29.24% to 74.36%.

Future decision benchmarks must record and validate at least:

- primary output mode;
- component preset;
- requested and selected minimum k-mer count;
- continuous-full decision reason;
- continuous-full phase time.

The `mintx_unitigs` alias now uses a neutral component preset so that component
tuning cannot silently mutate graph-level thresholds. It is a matched
primary-output-mode ablation, not the old legacy preset.

## Residual quality gap by scenario

| scenario | MinTx MCC | MinTx switch AUPRC | mapped % | k-mer recall | path chimera rate |
| --- | ---: | ---: | ---: | ---: | ---: |
| clean | 0.974 | 0.965 | 90.12 | 0.936 | 0.107 |
| degraded | 0.949 | 0.692 | 76.35 | 0.813 | 0.082 |
| low depth | 0.859 | 0.783 | 99.75 | 0.806 | 0.016 |
| high error | 0.773 | 0.575 | 24.06 | 0.617 | 0.043 |
| ambiguity | 0.879 | 0.848 | 81.51 | 0.797 | 0.110 |

The clean case is already near the external frontier. High error is the main
joint MCC/switch failure and has a severe coverage deficit. Degraded data has
strong Gene-DE MCC but weak switch AUPRC, so it should be treated as an
isoform-separation problem rather than only a read-coverage problem.

## Performance diagnosis

Mean MinTx assembly time is 15.10 seconds, of which 14.16 seconds is reported
inside `continuous-full`. The end-to-end non-assembly remainder is about 6.33
seconds. A 2x speedup over TransLiG requires end-to-end time at or below 9.50
seconds, leaving an assembly budget of about 3.17 seconds.

The `precise` profile is the key architectural control:

- assembly: 3.12 seconds;
- end to end: 9.39 seconds;
- MCC: 0.856;
- switch AUPRC: 0.689.

Compared with `precise`, the noisy product chase buys 0.030 MCC and 0.084
switch AUPRC at a cost of 12.04 end-to-end seconds. The next cycle should not
optimize every stage equally. It should identify the smallest noisy-candidate
subset that produces those gains and invoke it only where needed.

## Prioritized implementation plan

### P0: lock benchmark semantics

Status: completed in this rebaseline.

1. Keep `mintx` aligned with product `continuous-full`.
2. Keep `mintx_unitigs` as a graph-threshold-matched ablation.
3. Fail benchmark QA when mode, preset, or requested/selected k-mer thresholds
   are missing or unexpected.
4. Keep the explicit `min-count=2` panel as sensitivity evidence, not as the
   product baseline.

### P1: split and profile `continuous-full`

Instrument subphases inside `stitch::run_continuous_full`:

1. read/unitig indexing;
2. component-spanning candidate generation;
3. proper-mate additive and singleton-tip candidates;
4. terminal replacements and incumbent overhang passes;
5. final candidate scoring, deduplication, and selection.

Gate A: account for at least 95% of current `continuous-full` time with stable
subphase counters on all 25 cases.

### P2: make noisy chase component-selective

Use `precise` as the base execution path. Escalate a component only when
truth-free signals indicate unresolved evidence, such as incomplete read-kmer
coverage, unresolved branch structure, or unused proper-mate support.

Implementation order:

1. share read/unitig indexes between precise and escalation passes;
2. impose per-component candidate and time budgets;
3. stop escalation when marginal read-kmer coverage or pair-support gain falls
   below a threshold;
4. retain a diagnostic FASTA and reason code for every promoted noisy record.

Intermediate gate: assembly at most 7.5 seconds with MCC and switch AUPRC no
more than 0.02 below the current product baseline.

Final performance gate: assembly at most 3.17 seconds and end-to-end at most
9.50 seconds.

### P3: recover high-error coverage separately

Do not couple high-error recovery to the general noisy chase. The current
solid-spectrum detector reported the standard path on all five high-error
cases, so its trigger does not recognize this failure class.

Run bounded probes for adaptive solid thresholds, error-tolerant graph edges,
and low-abundance rescue. Promote only a rule that improves all five high-error
cases without regressing clean/degraded/ambiguity FPR or chimeric rate.

High-error gate:

- MCC at least 0.90;
- switch AUPRC at least 0.85;
- mapping at least 70%;
- k-mer recall at least 0.80.

### P4: target isoform separation

Attribute the product-versus-precise and product-versus-unitigs switch gains to
individual promoted records and candidate families. Focus first on degraded,
low-depth, and ambiguity cases. Rank candidate families by switch gain per
millisecond and per added base, then retain only truth-free features that are
stable across seeds.

Scientific release gate:

- overall MCC at least 0.908;
- overall switch AUPRC at least 0.879;
- FPR at most 0.024;
- no scenario-level MCC or switch regression larger than 0.02.

### P5: rerun public evidence with the product profile

The existing public bootstrap used the legacy unitigs/min-count=2 runner and
cannot validate the current product. Re-run product `continuous-full` on the
three abundance panels, then add two or three public studies with replicate
condition contrasts before making an external validity claim.

## Reproducibility and QA

- Product summary: `work/decision-fidelity-v3/summary/`
- Explicit min-count=2 sensitivity: `work/decision-fidelity-v2/summary/`
- Product report artifact: `work/decision-fidelity-v3/report/artifact.json`
- Independent QA: 16/16 checks passed.
- Bench tests: 1,017/1,017 passed after the final runner refinements.

Confidence: share with caveats. The synthetic comparison is internally
consistent and independently checked, but only five seeds are available and
the public evidence has not yet been re-run with the product profile.
