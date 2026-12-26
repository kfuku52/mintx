# Mintx RNA-seq benchmark at five million pairs

## Recorded run

**Single-trial continuation.** The [checkpoint](evidence/phase1_single.json) records the campaign and verified handoffs.
All 16 fresh QC archives passed revalidation. Every run has at least five
million passing pairs and matches the prior nested sample. The first three
rice jobs finished under the original design. The fourth, RNA-Bloom
`137131122`, was already running at the switch. It finished with exit 0.
The relay confirmed all 34 original handoffs before submitting the first
single, `SRR8306012-rnaspades.3` as job `137132402`. Only trial 3 ran.
It exited 0 with scores, including partial and chimera counts, on an
exploratory reference. The QNAP receipt and cleanup matched. The next
single is `SRR8306012-translig.3`, job `137132974`.

The four rice conditions contribute **trial 1** each, including a failure or
timeout if that was the first measurement. Keep their warmups and other trials
separately in the original archives. Each of the 60 remaining conditions runs
once, without a warmup. The unchanged node starts at 3 and stops after 3, so
that single scored observation has suffix `.3`. There are no synthetic earlier
units. The primary comparison has 64 scheduled observations. Runtime is
preliminary. Rice had a preceding warmup, later runs did not, and there is
no estimate of repeat variability for the singles. Do not infer a speedup,
substitute later successes or pool the extra rice trials.

**Phase 0 verified.** The supplied export identifies commit
`b539291267ec5f771d1eb2b82a1002069af696c0`. It has no Git database.
The [freeze](evidence/phase1_lock.json) fixes the 68-file Mintx implementation,
Cargo.lock, tests, prior panel, reference and index identities, comparison scripts,
external tool versions and hashes. The [check record](evidence/phase1_checks.json)
distinguishes local tests and historical SHIROKANE metadata from live results.

The [first QC recovery](evidence/phase1_recovery.json) and
[initial launch](evidence/phase1_status.json) are historical. The initial
campaign is retired. Leave owners, fences, receipts and failed job evidence
intact. Never resume the retired campaign or the four-trial controller.

Old proof `137114846` and build `137114858` passed archive and cleanup rechecks.
QC `137115000` exited 1 after 315 seconds. Only three hash checks survived in
the 43-byte scheduler log. No ready record, ZIP or QC result existed.
Diagnostic `137115181` reproduced the exception on the same host with the
original package and image, before opening reads. Strict module loading passed.
The worker detected four Lustre mounts inside Apptainer. The old shell did
not inherit the error trap inside the redirected function, so the traceback
remained in scheduler scratch. The replacement records a phase and exit code
and hands off failures from the parent shell, including redirected logs.

In diagnostic `137115380`, explicit mount exclusions alone still exposed four
Lustre filesystems. An allowlisted environment for the Apptainer launcher
reduced that count to zero. The container used `/bench`, `/localhome` and
`/bench/tmp` on the same local device and passed tool checks. Both diagnostics
used the pinned image without public reads and passed QNAP verification and
cleanup. The pinned node script had to change, so the sole replacement uses
the `02` campaign prefix and the same source, panel, image and resource limits.

The two packages differ only in four orchestration files and their checksum
manifest. Build `137115487` reverified all 4,330 vendor files. Its 333 Linux
tests matched the 334 macOS tests except for the macOS-only graph test.
The Linux rebuild differs in binary hash from the retired build. Embedded
vendor paths, symbols and some machine code differ. Byte reproducibility
across builds is unproven. All replacement jobs require the single new
binary hash in the recovery checkpoint. No old QC or timing results carry over.

## Phase 0

The [prior study](v3_low_depth_2026-12-22.md) checked the complete paired files
before sampling. The read-only cluster preflight compares the 16 saved QC records
with those in the snapshot, checks index metadata hashes, tests cache availability
and stats the 32 compressed files. They total 21,596,401,979 bytes. The earlier
159,667,233 paired records give zero historical shortfalls. ENA metadata alone
cannot establish the passing population.

| Run | Group | Prior pairs | Reference comparison |
|---|---|---:|---|
| SRR12023559 | eukaryote | 18,930,413 | matched label |
| SRR8306012 | eukaryote | 10,669,955 | exploratory |
| SRR9945457 | eukaryote | 7,815,736 | exploratory |
| SRR26924267 | eukaryote | 9,692,168 | matched label |
| SRR31059543 | eukaryote | 13,448,221 | matched label |
| SRR10584696 | eukaryote | 10,445,290 | exploratory |
| SRR6475615 | eukaryote | 17,056,967 | matched label |
| SRR32097004 | eukaryote | 9,185,955 | matched label |
| SRR32251897 | bacterium | 6,373,054 | matched label |
| DRR191208 | bacterium | 6,491,544 | matched label |
| SRR14352896 | bacterium | 7,630,444 | matched label |
| SRR24874357 | bacterium | 8,592,743 | exploratory |
| SRR5441788 | bacterium | 9,461,470 | matched label |
| SRR11747727 | archaeon | 7,920,254 | exploratory |
| DRR1063495 | archaeon | 8,385,893 | matched label |
| SRR10586505 | archaeon | 7,567,126 | matched label |

On the compute node, recheck both compressed lengths, public MD5 and SHA-256,
gzip EOF, record structure, sequence and quality lengths, printable Phred+33,
paired IDs, orientation tags and unique spot IDs. Here a passing pair means both
mates pass these checks and neither has an explicit CASAVA failed-filter flag.
Missing filter flags use the prior FASTQ convention. The files cannot establish
unreported instrument filters. Equal sequences from distinct spots remain valid.
Malformed data fails the unit. Report passing and total counts, lengths and
shortfall. A changed population or shortfall blocks comparison. Never pad, pool,
replace a run, infer pairs by halving registered reads, or silently change depth.

The snapshot sampler draws once per spot without replacement, seed 20261221.
Generate both depths in input order and require the prior one-million-pair
hashes and bases. Record both five-million-pair SHA-256 values and bases.
Freshly prepare the inputs on each node, check the same QC, tool identities and
expressed target set before timing, and recheck input hashes after each trial.
Compute the Salmon selection once per eukaryote at QC. Preserve its small ID
file in the campaign as a dependency and verify it against the archived QC
fingerprint for each method. This avoids four separate TPM threshold decisions.
Recreate bacterial and archaeal depth locally and require the same set of IDs.
A discrepancy halts the campaign. All 16 QC jobs precede assembly.

## Reproducing the benchmark

The compute and storage aliases (benchmark-compute and benchmark-storage)
and paths under /opt/benchmark and /mnt/benchmark-storage are examples.
Configure a separate workspace and your own SSH aliases for a new run.
The recorded campaign cannot be resumed with the distributed scripts.

The Git reference in the lock resolves to the same implementation, tests
and Cargo files used for the run. The lock, node script and scoring source
checks for local replay use the distributed files. The archived packages,
receipts, measured binaries and their recorded hashes describe the original
execution. An archive made from this copy will have a different checksum.

Run the local checks from the repository root with Python 3.11.

    python3 -B -m unittest discover -s bench -p 'test_phase1*.py'
    bash -n bench/phase1_node.sh
    bash -n bench/phase1_build.sh

## Phase 1 design

Follow the [main comparison plan](v3_multispecies_plan.md) with the sampling
change above. The frozen package retains the original repeat settings.
The schedule specified 82 jobs and 94 archive units, counting proof, build,
16 QC, 16 original rice units and 60 singles. Rotate the initial tool
across runs, use fresh directories and score every measured success. The
first block is rice with Mintx. The method list is closed.

| Method | Frozen invocation details |
|---|---|
| Mintx 0.3.11 | Frozen source, four threads, organism from panel, both auto modes, node scratch, default filtering |
| rnaSPAdes 4.3.0 | Four threads, 12 GB tool setting, transcripts FASTA per existing runner |
| TransLiG 1.3 | Native local copy, paired FASTQ, minimum length 200, k 31 |
| RNA-Bloom 2.0.1 | Four threads, `-rcr`, 8 GB Java heap and 6 GB direct memory caps |

Use the prior read-only panel and tool caches. Build with the pinned Rust
1.94.0 offline archives, lock and verified vendor files. Run full workspace
all-targets and doc tests. Verify the source manifest again. Lock the release
binary hash from the build. Require the image hash, external executable hashes
and versions, TransLiG tree digest and scoring executable versions and digests.
Keep heavy work under private XFS scheduler scratch. Copy the image, inputs,
references, indices and supporting tools locally at 20 MiB/s. Use contained
Apptainer with local home, cache and temporary directories. Reject Lustre
mounts in the container. Assembly commands receive only the paired inputs.

Request `mjobs.q`, `cpu_arch=xeon`, one host, four `def_slot` slots,
`mem_req=5G,s_vmem=5G` per slot and 17 h per job. Require the same exact
CPU model across measurement blocks. The queue also offers EPYC hosts.
The per-trial timeout here is **180 minutes** to fit four trials plus preparation,
scoring and archival in that allocation. The earlier single-trial job allowed
16 h per tool. Report any censoring and avoid cross-depth timing claims.
The environment is shared and unpinned. The continuation prints per-condition
JSON with selected unit, job, status, individual FASTA hash, scores and costs.
Report failed or censored attempts separately. Warmups are excluded.
Record wall and CPU seconds, individual-process peak RSS, sampled process-group
RSS and sampled work-directory bytes. These exclude staging and scoring.
Group RSS can double-count shared pages and short spikes can be missed.
Anonymous scratch is outside the directory estimate. Keep Mintx fragment
writes separate. Scheduler-wide maxrss, when needed, comes from accounting by
job ID and spans the entire block. Never substitute it for per-trial RSS.

For eukaryotes use Salmon against the prior index, TPM ≥ 1 intersected with
nuclear IDs. Score one-to-one recovery at bilateral 90% and 95%, identity ≥ 95%
and aligned length ≥ 100 bp. F1 in percent is 200 times matches divided by
outputs plus eligible targets. Count partial outputs with ≥ 90% query coverage
and no bilateral 90% hit, including secondary hits in the search. Use the prior
genome split-alignment chimera candidates. For bacteria and archaea, use primary
genome mapping and the prior unique-depth CDS eligibility, circular-origin
handling, single-output recovery and incompatible unique split rules. Report
short CDS recovery separately. Transcript partial counts do not apply to CDS.
Both paths record FASTA size, N50, short outputs, alignment hashes and properly
paired remapping over ten million reads. Keep bacteria, archaea and eukaryotes
separate, retain the five exploratory labels and keep every failure and timeout.
No ranking or speedup can be inferred from the prior counts or synthetic tests.
