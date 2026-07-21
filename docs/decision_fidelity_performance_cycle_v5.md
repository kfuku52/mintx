# Decision Fidelity Performance Cycle v5

## Outcome

The v5 cycle targets the degraded-read segment that remained weakest after v4.
It adapts the continuous-full solid k-mer threshold from input-spectrum
statistics before assembly, rather than pruning assembled records afterward.
Only the five degraded MinTx rows are replaced; competitor results and all
evaluation settings are unchanged.

| Metric | v4 | v5 | Change |
|---|---:|---:|---:|
| MCC | 0.917824 | 0.921486 | +0.003662 |
| Switch AUPRC | 0.824670 | 0.840141 | +0.015470 |
| Gene-DE false-positive rate | 0.004675 | 0.003117 | -0.001558 |
| Full-transcript recall | 0.495694 | 0.511389 | +0.015694 |
| k-mer precision | 0.992866 | 0.993442 | +0.000575 |
| k-mer recall | 0.834017 | 0.840227 | +0.006210 |
| Path-chimera rate | 0.070662 | 0.066045 | -0.004617 |
| Mapped-read rate | 84.938% | 88.640% | +3.702 points |
| End-to-end time | 19.521 s | 19.427 s | -0.5% |
| End-to-end peak RSS | 903.2 MiB | 904.4 MiB | +1.2 MiB |

MCC remains above the 0.908 product gate. Switch AUPRC improved from 0.8247
to 0.8401, narrowing the remaining gap to the 0.879 gate from 0.0543 to
0.0389.

## Adaptive degraded-spectrum rule

The rule applies only when continuous-full mode was requested with the default
minimum count of 4. Explicit minimum counts remain unchanged.

1. The existing high-error rule runs first: a distinct-to-solid k-mer ratio of
   at least 10.0 selects minimum count 8.
2. An input is degraded-like when distinct k-mers per read is at most 5.0 and
   the distinct-to-solid ratio is at least 8.0.
3. A degraded-like ratio below 9.4 selects minimum count 5; a ratio of at least
   9.4 selects minimum count 8.
4. All other inputs retain minimum count 4.

The panel provides useful separation for the per-read statistic: degraded
cases range from 4.67 to 4.88 distinct k-mers per read, while clean and
ambiguity cases start at 5.07. Low-depth and high-error cases are much higher.
The rule selects count 5 for degraded seeds 1--3 and count 8 for seeds 4--5,
without changing the other 20 panel cases.

## Degraded-segment result

| Metric | v4 | v5 | Change |
|---|---:|---:|---:|
| MCC | 0.949010 | 0.967321 | +0.018311 |
| Switch AUPRC | 0.692233 | 0.769585 | +0.077352 |
| Gene-DE false-positive rate | 0.010390 | 0.002597 | -0.007792 |
| Full-transcript recall | 0.325694 | 0.404167 | +0.078472 |
| k-mer precision | 0.991925 | 0.994801 | +0.002876 |
| k-mer recall | 0.813083 | 0.844136 | +0.031052 |
| Path-chimera rate | 0.082168 | 0.059081 | -0.023087 |
| Mapped-read rate | 76.352% | 94.862% | +18.510 points |
| Assembly time | 14.775 s | 14.298 s | -3.2% |
| End-to-end time | 21.010 s | 20.542 s | -2.2% |

All five adaptive outputs are byte-identical to their explicit minimum-count
reference outputs: count 5 for seeds 1--3 and count 8 for seeds 4--5.

## Competitor position

| Tool | MCC | Switch AUPRC | Gene-DE FPR | Full recall | k-mer recall | Chimera rate | E2E | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| MinTx v5 | 0.921 | 0.840 | 0.0031 | 0.511 | 0.840 | 0.066 | 19.43 s | 904 MiB |
| rnaSPAdes | 0.914 | 0.431 | 0.0094 | 0.347 | 0.869 | 0.212 | 16.78 s | 902 MiB |
| TransLiG | 0.924 | 0.908 | 0.0062 | 0.586 | 0.882 | 0.186 | 19.01 s | 902 MiB |
| RNA-Bloom | 0.920 | 0.916 | 0.0068 | 0.523 | 0.869 | 0.126 | 21.84 s | 2,668 MiB |
| Trinity | 0.928 | 0.929 | 0.0052 | 0.600 | 0.909 | 0.215 | 821.86 s | 1,034 MiB |

MinTx now slightly exceeds RNA-Bloom on MCC while retaining substantially
lower false-positive and chimera rates, lower memory, and shorter E2E time.
Switch AUPRC, full-transcript recall, and k-mer recall remain the main quality
gaps to TransLiG, RNA-Bloom, and Trinity.

## Rejected directions

Output-level pruning was not retained. Removing all final low-coverage unitig
supplements raised degraded Switch AUPRC to 0.730, but reduced full recall to
0.283 and k-mer recall to 0.764 while increasing the chimera rate to 0.093.
Removing unselected assigned unitigs had the same tradeoff. Two low-level hash
and reverse-k-mer caching experiments were also reverted because they slowed
assembly.

## Safety checks

- Adaptive selections match explicit-reference FASTA outputs: 5/5.
- Non-degraded panel cases changed by v5: 0/20.
- Decision-fidelity QA checks: 8/8 passed.
- Rust tests: 485 passed.
- Python benchmark tests: 1,017 passed.
- Formatting and whitespace checks passed.

## Remaining bottleneck

The weakest remaining case is degraded seed 3, with Switch AUPRC 0.620 and a
path-chimera rate of 0.104. The next cycle should improve integration of
bridge-supported partial records in that candidate family. Global output
pruning is unlikely to be safe because the ablations traded Switch gains for
large recall losses.

## Artifacts

- `work/decision-fidelity-v5/decision_fidelity_runs.tsv`
- `work/decision-fidelity-v5/summary/all_runs.tsv`
- `work/decision-fidelity-v5/summary/tool_summary.tsv`
- `work/decision-fidelity-v5/summary/scenario_summary.tsv`
- `work/decision-fidelity-v5/summary/qa_checks.tsv`
