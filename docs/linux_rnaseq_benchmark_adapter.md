# Native Linux RNA benchmark adapter

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

This adapter describes the 2026-10-02 Mac Docker ARM64 setup. The current
Audrey1 x86_64/Apptainer environment has its own
[execution and migration record](sota_benchmark-storage_migration_plan_2026-10-03.md).
The ARM64 synthetic fixture is not evidence of external-assembler reruns on Audrey1.

`bench/run_linux_rnaseq_benchmark.py` prepares immutable plans and executes each
tool in a fresh native Linux ARM64 container. External assembler arguments come
from the existing `run_real_rnaseq_assemblers.py::build_specs`; that entrypoint and
its command contract are unchanged. `bench/linux_rnaseq_benchmark_inner.py`
observes the command inside the container.

The 2026-10-02 implementation has 25 affected unit tests and a synthetic native
Docker integration check. The fixture runs a small Python child, hashes a tiny
synthetic file, and confirms GNU time parsing, cgroup limits and native
`linux/aarch64`. The fixture performs no assembler workload. Its current evidence
is `work/sota-20261002/linux-bench/latest-observer-fixture.json`.

## Fixed environment and command scope

The prepared image ID is
`sha256:0b52807afdded1833fdc4a4198f2042144f78ad1aef067ec34c6fabc29c400d8`.
The image contains SPAdes 4.3.0, RNA-Bloom 2.0.1, Trinity 2.15.2, TransLiG 1.3,
minimap2 2.30 and Bowtie2 2.5.4. Every execution checks the image, server native
architecture, Docker version/kernel/cgroup version and recorded VM capacity.

| Setting | Declared value |
| --- | --- |
| Container CPU quota | 8 CPU equivalents; actual `cpu.max` is checked |
| Container RAM | 7 GiB = 7,516,192,768 bytes; actual `memory.max` is checked |
| Container swap allowance | 0; `--memory-swap 7g` with `--memory 7g`, actual `memory.swap.max=0` |
| Docker VM total RAM | 8,214,585,344 bytes; distinct from the container limit and host RAM |
| Docker VM CPUs | 12; distinct from the container quota and tool thread arguments |
| SPAdes memory knob | `-m 6`; threads `-t 8` |
| Trinity memory knob | `--max_memory 6G`; threads `--CPU 8` |
| RNA-Bloom memory knob | `JAVA_TOOL_OPTIONS=-Xmx6g`; threads `-t 8`; argv remains the existing contract |
| TransLiG | Existing `-t 200 -k 31`; `-t` sets contig length, not threads; common CPU/RAM quota applies |

These tool-specific knobs do not represent equal native allocation semantics.
MinTx and TransLiG receive the common container limit. The 6 GiB Java heap cap
also leaves native JVM memory subject to the 7 GiB total limit. The complete tool
environment map participates in the environment and configuration signatures.

MinTx's current explicit adapter profile is the fixed **refinements-v3 off**
snapshot, tree SHA
`f9f443ab4c1d4a5f9c94d1fe944f989e24fddcadcf79d2e9c3784b43cd1103e4`,
native binary SHA
`8ac66b8aa33714dcb7defa27768228ab30c502260bcb9967ae468c6e2414c021`.
It requires the same paired inputs, v2 engine, balanced profile, eight threads
and right-mate reverse complement as the recorded baseline command. Read store,
local repair and fragment validation are off. Output paths alone are rewritten.
A future v6 candidate needs a separate explicit frozen source/image/binary/CLI
profile. A current working-tree binary cannot replace this v3 identity.

## Measurement definitions

All five tools use **`gnu_time_max_rss_bytes`** as the primary memory metric.
The inner observer invokes `/usr/bin/time -v -o gnu-time.txt -- COMMAND` and
converts its Linux maximum-RSS KiB value to bytes by multiplying by 1024.
This preserves the existing resource table's `peak_rss_bytes` contract. Linux
resource usage reports the largest child RSS for child accounting; it does not
sum simultaneous resident sets across a process tree. Thus this metric must be
described as GNU time maximum RSS, including for multi-process assemblers.
[Linux getrusage manual](https://man7.org/linux/man-pages/man2/getrusage.2.html)

`peak_cgroup_memory_bytes` is a separate secondary total-memory metric. It is the
fresh container's cgroup-v2 `memory.peak`, including descendants, observer,
charged page cache and kernel memory. It includes pre-timing file verification
as well as the assembler command. It is neither RSS nor a cache-free simultaneous
process-tree resident sum. The raw `memory.current`, `memory.peak`, `memory.max`,
`memory.swap.max`, `memory.stat`, `memory.events` and `cpu.max` are saved before
and after the command; event deltas retain OOM evidence.
[Kernel cgroup v2 reference](https://docs.kernel.org/admin-guide/cgroup-v2.html)

Wall time and exit status also come from inner GNU time. Tool stdout/stderr,
signal, timeout, child return code and Docker daemon exit/OOM state are retained.
Host Docker-client elapsed time is diagnostic metadata; host Docker RSS is never
used as assembler memory. Work-directory size is sampled every five seconds and
at completion, so `peak_work_bytes` is an observed sample maximum rather than an
exact filesystem peak.

The actual initial cgroup snapshot is persisted before command launch. The
stopped container is inspected before removal. If the observer itself dies,
missing final RSS/peak/events remain missing and `resource_observation_complete`
is false. Nonzero exit, signal, timeout, OOM or missing/invalid measurement fails
the run; no host metric or zero value substitutes for missing observations.

## Provenance, fresh work and cache policy

Preparation records immutable image ID; source manifest; each tool's executable
file/JAR identities; input SHA/size; commands; tool versions; bench-script SHA;
configuration SHA; and input/environment signatures. Prior verified input SHA
declarations avoid scanning large reads during preparation. Every container
reverifies the full input, binary and script contents before timing, establishing
the declared warm-input-cache policy for all tools. Locale is C; HOME and TMPDIR
are new owned directories. Network is disabled during workloads.

Each plan receives a timestamp/UUID output root. Each tool/phase/replicate gets a
new work directory and container. The repository is mounted read-only; only the
new root is writable. The existing runner's tool output parent is created before
launch. TransLiG's relative cleanup/log writes occur inside this isolated work
directory. Existing inputs and prior results remain intact.

Completed assemblies and MinTx FA/GFA/TSV artifacts are retained before optional
removal of that run's work directory. A plan can execute once; failure and
interruption are recorded, and retry uses a new plan. Checkpoints never become
fresh measured runs. Changing a frozen script rejects execution of the old plan.

## Benchmark and mechanism modes

`benchmark` mode declares MinTx v3 plus all four external tools, at least one
warmup and three measured repeats each. Order rotates deterministically. Tools
run sequentially under `--exclusive-cpu-slot`. Warmups are excluded from
`resource_runs.tsv`; `assembler_resources.tsv` uses medians only when every
declared repeat succeeds and the tool's assembly SHA is identical across repeats.
Missing repeats or output divergence block that tool's median and quality input.
Raw runs, `gnu-time.txt`, cgroup snapshots and JSON journals remain inspectable.

`mechanism` mode declares exactly one external tool, one warmup and zero measured
resource repeats. Execution requires `--mechanism-only`. It retains the assembly
and direct observation in `mechanism_observation.tsv` for full quality evaluation.
It creates no resource comparison TSV or medians and records
`resource_superiority_claim_allowed=false`. Concurrent development jobs are
allowed only for this mechanism scope; their observations support no resource
superiority claim.

The prepared DRR016127 1M plans and exact commands are in
`work/sota-20261002/linux-bench/adapter-preparation.json`. The current rnaSPAdes
completed mechanism plan used this command (a repeat requires a fresh plan):

```sh
python3 bench/run_linux_rnaseq_benchmark.py execute \
  --plan work/sota-20261002/linux-bench/runs/20261002T113218Z-v3-7f2b3f1b59c8/plan.json \
  --mechanism-only --evaluate
```

The separate prepared five-tool v3 benchmark plan is
`work/sota-20261002/linux-bench/runs/20261002T113218Z-v3-6de1d5f254a5/plan.json`.
It is preparation for the declared baseline, not evidence for a future v6
candidate or permission to start quiet resource comparisons during development.
The [completed native rnaSPAdes quality comparison](sota_linux_native_comparison_2026-10-02.md)
records its outcome and the remaining recovery gap without a resource claim.

## Native quality evaluation and remaining evidence

`--evaluate` runs the existing full evaluator inside the same immutable native
image using the fresh retained assemblies, paired reads, cDNA, genome,
annotation and Salmon quantification. The reference and executable identities
are verified before evaluation. Reference recovery, read remapping and chimera
metrics are all enabled; completed output must contain exactly the selected
tools and a common evaluation signature.

The prepared native quality signature is
`64ab9837c8b7db24a3027d5b9632da380b95198b3f29fe06dd77ad8105babe4a`,
from `work/sota-20261002/extension1024-1m-linux-quality/metrics/evaluation_inputs.json`.
The adapter rejects completed evaluation under a different signature. Historical
macOS quality signatures and tables cannot be silently combined with this one.
BUSCO is not prepared here; the full comparison summarizer additionally requires
verified BUSCO full tables and consistent lineage/denominators. These development
plans do not freeze a holdout panel or establish SOTA.

Affected verification:

```sh
python3 -m unittest bench/test_run_linux_rnaseq_benchmark.py -v
python3 work/sota-20261002/linux-bench/check_observer_fixture.py
```

The 25 tests cover strict RSS/time parsing, actual limits, input/source changes,
OOM/signal failures, Docker-client RSS exclusion, owned output parents, exact
external argv, mode boundaries, complete quality signatures/tool rows and repeat
output divergence. No holdout raw read body is acquired by these checks.
