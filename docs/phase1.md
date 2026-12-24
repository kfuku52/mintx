# Mintx RNA-seq benchmark at five million pairs

## Recorded run

**Phase 0 verified, campaign started.** The supplied export identifies commit
`b539291267ec5f771d1eb2b82a1002069af696c0`. It has no Git database.
The [freeze](evidence/phase1_lock.json) fixes the 68-file Mintx implementation,
Cargo.lock, tests, prior panel, reference and index identities, comparison scripts,
external tool versions and hashes. The [check record](evidence/phase1_checks.json)
distinguishes local tests and historical SHIROKANE metadata from live results.

See the [launch checkpoint](evidence/phase1_status.json) for IDs, endpoints and
outstanding work. Proof job `137114846` exited 0. A read-only recheck matched
the verified QNAP archive and both cleanup records and confirmed the staged
ZIP was absent. Linux build `137114858` passed 333 tests and the same archive
and cleanup checks. The 334th local test is macOS-only in
`crates/mintx-v3/src/graph.rs`. The other test names matched. Job `137115000`
started the first public QC run. Fresh panel eligibility and performance
results remain pending. Use this same copy and interpreter for the entire campaign.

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

Host names and local paths in the benchmark examples are placeholders. Configure your own compute and storage hosts before use. The checkpoints describe historical runs. Private relay and job recovery instructions are omitted.

Run the local checks from the project root.

    python3 -B -m unittest discover -s bench -p 'test_phase1*.py'
    bash -n bench/phase1_node.sh bench/phase1_build.sh

## Phase 1 design

Follow the [main comparison plan](v3_multispecies_plan.md). The normal schedule
has 82 jobs and 274 archive units, counting the proof, build, 16 QC jobs and
64 run–method blocks. Each block uses one warmup and three timed repeats in
fresh directories. Rotate the initial tool across runs and score every measured
success, including distinct FASTAs. This gives 192 planned measurements.
The first block is rice with Mintx. The method list is closed.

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

Request `mjobs.q`, one host, four `def_slot` slots, `mem_req=5G,s_vmem=5G` per
slot and 17 h per job. Require the same CPU model across measurement blocks.
The per-trial timeout here is **180 minutes** to fit four trials plus preparation,
scoring and archival in that allocation. The earlier single-trial job allowed
16 h per tool. Report any censoring and avoid cross-depth timing claims.
The environment is shared and unpinned. The controller prints per-condition
JSON with completion statuses, individual FASTA hashes and scores, and median
and range for available successful measured costs. Warmups are excluded.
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
