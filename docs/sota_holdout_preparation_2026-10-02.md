# Independent holdout preparation and native Linux launch checks

Evidence under `work/` or machine-absolute paths is stored locally/on QNAP and is excluded from Git. Original receipts are not bundled on GitHub; see [evidence locations and current status](sota_publication_status_2026-10-04.md).

This document and the candidate JSON preserve the 2026-10-02 metadata-only
proposal; their unknown fields describe that dated snapshot. By 2026-10-04,
all 12 FASTQ files had been acquired and archived, and complete-input QC
passed for all six libraries. See the [current status](sota_publication_status_2026-10-04.md)
for observed pair counts and lengths. Exact strand orientation, complete
historical development exclusion and panel freezing remain unresolved.
The following metadata-preparation history does not supersede that update.

The six candidate libraries have verified primary run, experiment and BioSample
metadata, and all 12 advertised FASTQ objects respond to HEAD with the expected
byte sizes. No candidate read body, assembly or per-library quality result was
acquired. The candidate declaration remains `metadata_only_not_frozen`.
Actual mate length distributions, exact strand orientations and the complete
historical development exclusion are still unresolved. This preparation does
not establish SOTA.

The machine-readable record is
[`holdout-preparation.json`](../work/sota-20261002/holdout-preparation.json).
It preserves source URLs and cached-source hashes, unknown fields, conflicts,
native environment provenance, launch plans and both MinTx equivalence checks.

## Candidate metadata and source gaps

All six accessions occur in the data availability list of the
[CATS primary paper](https://www.nature.com/articles/s41467-026-72171-8).
Their paired RNA-seq layouts, six distinct canonical BioSample IDs and six
distinct study IDs were checked against ENA XML and file reports. The paper's
Supplementary Table 6 PDF was not successfully retrieved: attempts produced a
download interstitial, access restriction or transport failure. Its contents
are not assumed. The paper text and original ENA/GEO records were available.

| Run; BioSample; study | Library protocol in primary metadata | Read length evidence | Strand field needed for freezing |
|---|---|---|---|
| SRR33339778; SAMN48179641; PRJNA1256384 | Arabidopsis flowers, gh3.10 jar1-11 rep2; polyA-enriched directional mRNA prepared by Novogene. [GEO GSM8957742](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8957742) / [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX28584072) | No explicit nominal mate length. 300 bases per archived spot is an aggregate, not an actual length distribution. | Directional is explicit; `forward`/`reverse` remains unknown. |
| SRR30855151; SAMN44012920; PRJNA1167753 | Arabidopsis mock-treated leaves, biological rep3; TruSeq Stranded Total RNA with Ribo-Zero Gold. [GEO GSM8548493](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8548493) / [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX26253501) | Source explicitly says nominal 150×150 bp and 151×151 sequencing cycles. Actual archived distributions are unverified. | Stranded is explicit; read/transcript orientation is not assigned by this sample-specific record. |
| SRR32139880; SAMN46428570; PRJNA1216248 | Human SKMEL5-NT3; NEBNext Ultra RNA Library Prep Kit, oligo-dT enrichment. [GEO GSM8759556](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8759556) / [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX27485949) | No explicit mate length. Mean 300 bases per spot is not proof of a fixed 150bp library. | Directionality is not explicitly specified; retain unknown. |
| SRR7741229; SAMN09882485; PRJNA487361 | Human MDA_Lung_Rep1; oligo-dT mRNA isolation and TruSeq RNA Sample Prep Kit v2. [GEO GSM3351405](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3351405) / [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX4597519) | **Nominal/archive discrepancy retained:** GEO says 125bp/125bp. [NCBI run statistics](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=SRR7741229) report each mate average51/stdev0, agreeing with the ENA102-base spot descriptor. Actual ENA FASTQ histograms and the reason for the discrepancy remain unverified. | Sample-specific strandedness/orientation remains unknown. |
| SRR32903297; SAMN47621491; PRJNA1243442 | Mouse female B6 cerebral cortex, APP-PSEN1-Tardbp-Apoe heterozygote rep1; poly-T enrichment. [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX28178498) / [BioSample](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN47621491) | [NCBI run statistics](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc=SRR32903297) report each mate average150/stdev0; actual ENA FASTQ histograms are unverified. | The current design still permits either dTTP non-stranded or dUTP stranded preparation without identifying which was used. |
| SRR31588239; SAMN45147613; PRJNA1193574 | Mouse ovary stroma rep2; Nextera XT DNA library preparation from cDNA. [GEO GSM8661350](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8661350) / [ENA experiment](https://www.ebi.ac.uk/ena/browser/api/xml/SRX26953684) | No explicit mate length. 100 bases per spot does not prove every mate is 50bp. | RNA read orientation is not stated; retain unknown. |

Consequently all six `read_length` and `strand_protocol` fields remain null.
Two libraries are explicitly directional/stranded, but neither the proposed
two-read-length gate nor the two-exact-strand-protocol gate has passed.
Raw metadata QC must record each mate's length histogram, paired identifier
consistency, counts and quality encoding. Strand QC needs a declared reference
and method; a named kit alone is not used to fill an unverified orientation.
The human MDA study also describes xenograft/hybrid-genome work. Record species
QC before freezing without assuming that this particular library is mixed.

Targeted searches covered the six run and six BioSample IDs in bench/docs/README
sources and small existing work metadata/manifests. No reuse was found. The
known development runs DRR001237, DRR001624, DRR016127, DRR067136 and ERR1898120
have primary BioSample IDs SAMD00015861, SAMD00015768, SAMD00012350,
SAMD00057659 and SAMEA103939364; none overlaps the candidates. This is a partial
exclusion check, not a complete historical development ledger. Search scope
and primary development records are preserved in the JSON.

The later metadata-only follow-up is saved separately in
[`metadata_resolution_summary.json`](../work/sota-20261002/holdout-metadata-resolution/metadata_resolution_summary.json),
with seven current primary-record responses, URLs, retrieval timestamps and
SHA-256 values (33,876 metadata bytes; no read bodies). The NCBI records contain
40,450,715 reads per mate for SRR7741229 and 28,330,319 per mate for SRR32903297;
their per-mate averages reproduce the reported total base counts. These are
archive statistics, not measured ENA FASTQ histograms. The 125/125 nominal
sequencing description is preserved separately from archived51/51 statistics;
no undocumented trimming explanation is invented. Candidate `read_length`
fields remain null pending the declared actual-input QC.

SRR32903297's sample-specific experiment and study were reread. Neither selects
between the two chemistries, so strand remains unknown. `Forward`/`Reverse`
read roles, paired layout and PolyA selection do not identify transcript-strand
orientation. A sample-specific protocol or preregistered independent strand
QC is required before assigning that field.

The expanded exclusion check inspected 26 current source files containing
accession tokens, 58 explicit small work input/command/metadata files and all
1,333 locally reachable Git commits. The six proposed run/BioSample IDs appear
only in candidate metadata drafts, have zero historical source-diff hits, and
do not overlap the five observed development run/BioSample records. Detailed
commands, file hashes and matches are in
[`development-exclusion-evidence.json`](../work/sota-20261002/holdout-metadata-resolution/development-exclusion-evidence.json).
This establishes non-overlap in that declared search scope. Deleted or external
inputs and unrecorded human/team experimentation are not recoverable from that
search; `complete_historical_development_ledger_verified` remains false. No
candidate declaration was frozen or changed, and no holdout assembly or quality
outcome was inspected.

All full compressed FASTQs total 19,393,929,113 bytes (18.062 GiB). HEAD confirms
availability/advertised sizes; file contents and MD5 checksums are unverified.
After the environment and equivalence work, host backing free space was
15,141,408,768 bytes (14.102 GiB), below the raw input total even before
references, indexes, assemblies and scratch. Docker guest `df` advertises a
larger virtual filesystem and cannot substitute for host backing free space.
No unrelated Docker cache/image or existing input/result was deleted. Reserve
storage and select at least one full-depth case before freezing; current 1M
timings do not predict full-depth time or disk use.

## Existing launch failures and one native environment

The current macOS runner resolves `/opt/benchmark/user/miniforge3/envs/mintx-bench/bin`.
Actual version probes failed for rnaSPAdes/Python and Trinity/Perl with
`Bad CPU type in executable`; their installed interpreter packages are
`osx-64` on an ARM64 host. RNA-Bloom 2.0.1 reached Java 8 and failed because its
class-file version is 55 rather than the runtime's supported 52. Existing
user/system environments were preserved. Historical Trinity timing from
2026-07-27 describes a resumed checkpoint with a custom eight-worker executor
after the bundled macOS ParaFly ran serially; it is not a fresh comparable run.

The existing `mintx-translig:1.3` image was already Linux ARM64, contained
TransLiG 1.3 and native build tools, and was reused. One task image now contains
all tools with the full solved Trinity dependencies retained:

| Item | Verified installed runtime |
|---|---|
| Image | `mintx-sota-bench:20261002`, Linux ARM64; 4,926,597,233 bytes |
| Immutable image ID | `sha256:0b52807afdded1833fdc4a4198f2042144f78ad1aef067ec34c6fabc29c400d8` |
| Base ID | `sha256:ae5b5ebcee66bfff5aa150a1c2df3a6fa0179d6fe2860bbaf55df9b6657bbd4a` |
| Tools | MinTx 0.1.0; minimap2 2.30-r1287; Bowtie2 2.5.4; rnaSPAdes 4.3.0; RNA-Bloom 2.0.1; Trinity 2.15.2; TransLiG 1.3 |
| Interpreters | Python 3.12.12; Perl 5.32.1; OpenJDK 21.0.8 |
| Rust/Cargo | rustc 1.99.0 `(b940084d7 2026-09-28)`; cargo 1.99.0 `(5f94df478 2026-08-27)` |
| Environment lock | 341 packages; only `linux-aarch64`/`noarch`; solved compressed download 862,915,421 bytes |
| Actual Docker VM | Engine 29.8.0, kernel 7.0.12-linuxkit, 12 CPUs, 8,214,585,344 bytes RAM; cgroup v2 |

Version/help probes succeeded as launch checks, and 38 inspected ELF programs,
including SPAdes cores, Trinity Inchworm/Chrysalis/ParaFly, TransLiG cores,
Java and MinTx, are AArch64 with no unresolved libraries when inspected at
their resolved executable paths. No native incompatibility was observed.
External assembly workloads have not yet run.

Trinity usage returns 255, and TransLiG `-v/-h` returns 1 while printing the
expected version/help. Trinity's version command prints a network update-check
warning under `--network none` and exits 0. TransLiG's wrapper removes relative
`TransLiG_Out_Dir` and writes `log_temp` before handling even help/version;
smoke probes therefore used an ephemeral writable cwd. Its installed fastool
uses `gzopen/gzread` and links libz, so existing gzip inputs can be used without
creating duplicate plain FASTQs.

Build recipe, exact package URLs/checksums, logs and smoke stdout/stderr are
under [`linux-bench`](../work/sota-20261002/linux-bench).
The package lock SHA-256 is
`1395198f9c053e92dfe8bbac18d3356729e1a321c6cf89e543fd38bc0cbfd7ca`.
Bootstrap endpoints and actual runtime versions/hashes are recorded; the
micromamba `latest`/rustup script URLs alone are not presented as immutable
pins. The immutable image ID and explicit package lock define this installed
environment.

MinTx was built only from the fixed `sources/refinements-v3` snapshot, tree
SHA-256 `f9f443ab4c1d4a5f9c94d1fe944f989e24fddcadcf79d2e9c3784b43cd1103e4`.
The Linux binary SHA-256 is
`8ac66b8aa33714dcb7defa27768228ab30c502260bcb9967ae468c6e2414c021`.
Environment layers and the dedicated native-arm64 Cargo target cache remain
available: replace the fixed source context, preserve the lock, rebuild the
source layers, and record the new source/image/binary hashes. The current v3
fixture is not the final candidate declaration.

## Existing-development output equivalence

The immutable image ran the exact 100k/1M baseline commands with eight workers,
the same absolute bind-mounted repository/input paths and right-read reverse
complementation. Only executable/time wrapper/output-directory paths changed.
Read-store, local repair and fragment validation remained off.

| Workload | Eight assembly/GFA/confidence/tier hashes | Report excluding `_ms` fields |
|---|---|---|
| 100k vs `baseline-100k-1` | All identical | All 177 non-time metrics identical; 37 timing fields excluded |
| 1M vs `baseline-1m-2` | All identical | All 177 non-time metrics identical; 37 timing fields excluded |

The full argv, input hashes, workload schema, output hashes and complete report
diffs are saved in `linux-bench/equivalence-{100k,1m}/run.json` and
`equivalence-journal.jsonl`. Root host builds overlapped these checks.
Their diagnostic wall/RSS values are not resource-superiority evidence.

## Common-environment comparison procedure

[`external-launch-plan.json`](../work/sota-20261002/linux-bench/external-launch-plan.json)
contains exact rnaSPAdes, RNA-Bloom, Trinity and TransLiG argv generated by the
existing `build_specs()` contract, both development input sizes, isolated cwd
and output-candidate paths. That initial launch plan was not executed. The
[adapter's rnaSPAdes mechanism/full-quality result](sota_linux_native_comparison_2026-10-02.md)
is recorded separately. The proposed VM profile
uses memory knob 6 and a common 7GiB/no-swap container cap; a separate profile
retains historical memory knob 32. The latter still has only 8.215GB of VM RAM
and must not be described as a 32GB environment. TransLiG's `-t 200` controls
minimum contig length; its common CPU cap is provided by Docker, not that flag.

1. The [Linux resource adapter](linux_rnaseq_benchmark_adapter.md) is implemented,
   with 25 affected tests and a tiny native Docker fixture passing. Its fixed
   plans/commands are in `work/sota-20261002/linux-bench/adapter-preparation.json`.
   Complete clean external workload smoke on
   existing development inputs. Use `/usr/bin/time -v` inside the container and
   preserve the command/environment/input/binary identities. Capture cgroup
   `memory.peak`, `memory.stat` and `memory.events` before container removal.
   The cgroup peak covers descendants; total cgroup memory includes file cache
   and kernel memory and is distinct from process RSS. Freeze one primary RAM
   definition for every tool rather than mixing host-client RSS, individual
   process RSS and container totals.
   [Linux cgroup v2 reference](https://docs.kernel.org/admin-guide/cgroup-v2.html)
2. Resolve length/strand/source gaps and complete the development ledger using
   metadata/raw QC before inspecting heldout assembly quality. Choose depth,
   storage and common references/annotations/evaluation configuration. If a
   library cannot satisfy preregistered metadata eligibility, resolve or replace
   it before freezing rather than choosing from assembly scores.
3. Freeze the final v2 binary/configuration, environment and panel. Pin original
   FASTQ contents/checksums and the TPM>=1 expressed-population procedure. Keep
   preprocessing and all tool parameters declared and common input bodies
   inspectable.
4. Measure at least three independent completed fresh runs per tool/sample,
   with eight-thread caps, the same native image and memory/swap/cache policy,
   balanced tool order and exclusive CPU slots. Avoid checkpoint reuse. Preserve
   failures and OOM events; a constrained failure is not measured superiority.
   Demonstrate repeat output determinism or equivalent evaluation before using
   medians. Six samples × five tools × three repeats requires 90 assembly runs
   before evaluation/supporting panels.
5. Recompute all PAF/reference/expressed recovery and chimera guards under the
   frozen evaluation. Apply the evidence protocol's sample-level 20,000-replicate
   bootstrap, seed 20261002, familywise correction and positive lower-bound
   requirement against every comparator. Resource gates remain time<=75% and
   RAM<=60% of each comparator. Complete synthetic, SIRV/ERCC, abundance and
   decision panels with the same frozen candidate, then run the
   [evidence checker](sota_evidence_protocol.md).

No full holdout retrieval, new reference/index build or external assembler
comparison was started in this preparation.
