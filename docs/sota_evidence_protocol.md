# Held-out SOTA evidence checker

`bench/validate_v2_acceptance.py` checks regression and resource acceptance. Its
passing result explicitly has `claim_scope=acceptance_only`. The additional
`bench/validate_sota_evidence.py` checks the narrower, declared claim
`quality_preserving_resource_superiority_on_declared_panel`. Neither an
acceptance result nor a development summary establishes held-out superiority.

The checker requires rnaSPAdes, RNA-Bloom, Trinity, and TransLiG and allows
additional comparators. Existing real-RNA resource contracts remain wall time
at most 75% and peak RAM at most 60% of **each** selected external tool.
Bidirectional recovery counts and rates cannot regress; chimera counts cannot
increase; the other acceptance quality guards remain in force. Supporting
synthetic, spike-in, abundance, and decision panels must use the same frozen v2
candidate. Legacy-engine measurements cannot substitute for these panels.

## Frozen declaration and result manifest

Run `python3 bench/validate_sota_evidence.py --manifest results.json --out evidence.json`.
Paths are relative to `results.json`. Missing or invalid evidence returns
`status=insufficient_evidence`, `sota_established=false`, and exit status 1;
measured gate failures return `status=fail` and exit status 1. Only a complete
passing result has `sota_established=true`, limited to its declared panel.

`results.json` has these fields:

| Field | Content |
|---|---|
| `schema_version`, `claim_scope` | `1`, `quality_preserving_resource_superiority_on_declared_panel` |
| `candidate_tool`, `baseline_tools` | Candidate row name and all external row names |
| `candidate_provenance` | `engine: v2`, `source_revision`, `binary_sha256`, `candidate_command`, `configuration_sha256` |
| `holdout_plan`, `holdout_plan_sha256` | Path and exact hash of the frozen declaration |
| `real` | One result entry for every declared independent sample |
| `synthetic`, `spike_in`, `abundance`, `decision` | Nonempty supporting result lists |

The frozen declaration has `frozen_at` with timezone,
`candidate_provenance`, `development_biological_samples`,
`development_accessions`, `panel_specification`, and `samples`. Each sample
records `sample_id`, `biological_sample_id`, `accessions`, `species`,
`organism_group`, positive integer `read_length`, `strand_protocol`
(`unstranded`, `forward`, or `reverse`), and `depth` (`full` or `subsample`).
Biological sample and accession IDs cannot repeat or occur in the development
ledger. Another seed from the same biological sample is not another sample.

`candidate_command` is the frozen assembly argv array (or shell-quoted command).
Compute `configuration_sha256` with
`bench.validate_sota_evidence.candidate_configuration_sha256(candidate_command)`.
It hashes canonical JSON (`sort_keys=True`, `separators=(",", ":")`) of the
strictly parsed frontend and explicit options. The checker recomputes this hash;
a matching declared hash alone is insufficient.

Option order, `--option=value` versus `--option value`, supported short aliases
(`-1`, `-2`, `-o`, and standalone `-k`), and relocated paths are equivalent.
Input roles, repeated long-read cardinality, sidecar presence, orientation,
thresholds, budgets, profiles, and other explicit options remain significant.
Unknown options, duplicate singleton options (including conflicting engines),
extra positional arguments, and invalid numeric values are rejected. Defaults
are bound by the frozen binary hash; omitted options are not equated to explicit
defaults. Main `mintx assemble --engine v2` and standalone `mintx-v2` frontends
remain distinct. Wrappers must preserve their actual assembly argv in execution
records rather than submit a wrapper invocation as an assembly command.

The panel specification makes the study design visible before measurement:

```json
{
  "minimum_independent_samples": 6,
  "minimum_species": 3,
  "minimum_samples_per_organism_group": {"plant": 2, "human": 2, "other_animal": 2},
  "minimum_read_lengths": 2,
  "minimum_strand_protocols": 2,
  "minimum_full_depth_samples": 1,
  "required_synthetic_conditions": ["substitution", "indel", "uneven_coverage", "shared_exon", "paralog", "pcr_duplicates", "true_terminal", "one_sided_gap", "two_sided_gap", "ambiguous_phase"],
  "required_spike_truth_kinds": ["SIRV", "ERCC"]
}
```

These numbers and truth kinds are an example study design, not a general
definition of SOTA. They may be chosen before freezing. The checker requires
multiple independent samples, multiple species, and at least one full-depth
case for this cross-sample claim. Evidence cannot be selectively dropped after
the declaration is frozen.

## Result files

Each `real` entry contains `sample_id`, `biological_sample_id`, `accessions`
(matching the frozen declaration), `evaluation_started_at` with timezone
(after freezing), `input_signature` (SHA-256), `comparison`, `population`,
`pafs` (tool-to-PAF map), `resource_runs`, `candidate_execution`, and
`evaluation_inputs` paths.

`evaluation_inputs` points to the core evaluator's actual
`metrics/evaluation_inputs.json` document, including its `inputs` manifest.
The checker recomputes its signature and binds every compared quality row to
that signature. Real evidence requires current schema 4, both transcript
orientations (`-u b`), a genome index built with the same `splice:hq` preset,
and all reference, genome, and paired-remap stages enabled. The full genome,
index-builder byte identity and creation options bind the index cache key;
failed builds never publish a reusable index. Older protocol metadata,
missing reference/GTF-or-GFF/TPM inputs, absent tools, malformed digests, or
opaque matching signatures return `insufficient_evidence`.

Input and tool entries must retain nonempty paths, positive byte sizes and
SHA-256 digests. Tool paths may be inside the recorded immutable environment;
these are producer identities, not a claim of cryptographic execution
authentication. Repeated left/right read SHA sets cannot count as independent
samples even after relocating files, changing an opaque input signature, or
swapping mate roles. No current producer creates an aggregate held-out SOTA
manifest automatically. The native benchmark preserves the core document
and records its `evaluation_inputs` path; held-out manifest authors must add
that link. Synthetic and other supporting panels keep their existing contracts.

- `comparison` is `comparison_full.tsv`. Its time and RAM fields must be the
  medians of the comparable repeats, and all rows must have the same nonempty
  `evaluation_signature` from the common evaluation inputs/configuration.
  Every tool row also records its actual `assembly` path and
  `assembly_sha256`; the checker verifies the file contents.
  Generate a five-tool summary with repeat
  `--tool` arguments to `bench/summarize_real_rnaseq_benchmark.py`; the default
  three-tool invocation stays compatible.
- `population` is a TSV with unique `transcript`, positive `length`, and
  `expressed` (`0` or `1`, based on the declared TPM >=1 procedure) for all
  reference transcripts. The checker recomputes counts and recall from PAFs.
- PAF recovery requires one alignment with block length >=100, identity >=95%,
  and >=90% span coverage of both query and reference. Unknown targets,
  inconsistent lengths, malformed records, and count/rate disagreement fail.
- `resource_runs` is a TSV with `tool`, `replicate`, `status`, `seconds`,
  `peak_ram_gib`, `threads`, `environment_signature`, `input_signature`,
  `binary_sha256`, `command`, and `run_record`. Each tool needs at least three distinct
  completed repetitions with the same environment, input, and thread cap.
  Candidate commands and their actual execution records must normalize to the
  frozen configuration and use the frozen binary. Every resource output must
  have the exact assembly hash used by that tool's quality row; changed outputs
  need their own quality evaluation before combining them into a claim.
  Preserve full command/environment metadata behind the signatures. More
  repetitions are appropriate when noise remains.

`candidate_execution` is the completed assembly-producer JSON record for the
candidate quality row. Each resource `run_record` is its actual producer record,
with `status: ok`, `tool`, `replicate`, `command`, `binary_sha256`,
`input_signature`, `environment_signature`, `assembly`, `assembly_sha256`,
`seconds`, and either `peak_ram_gib` or `peak_rss_bytes`. Paths use the result
manifest's base directory; existing absolute native-run paths are supported.
The checker reads these files, verifies assembly bytes, and checks each resource
row's identity and measurements against its record. If an `inner` observer
record exists, its successful status and observed command are checked too.
Quality's producer command must match the frozen candidate even when all
resource rows agree among themselves.

This adds required evidence to schema 1 without changing existing file formats
or deleting old results. Older manifests lacking the frozen command or producer
linkage return `insufficient_evidence`; their declared hashes cannot establish
superiority. Existing native resource records already contain the execution and
assembly fields, but producers of held-out manifests must add the frozen
normalized command hash and the quality producer's `candidate_execution` link.
The native benchmark's whole-study `configuration_sha256` is a different hash;
it must not replace this candidate command hash. Supporting-panel provenance
checks retain their existing contract. Execution records and input signatures
are inspectable provenance, not cryptographic proof against fabricated records.

For each external tool, the result includes gained/lost transcript IDs and
paired recall differences for both reference and expressed populations. The
bootstrap resamples biological samples equally, never contigs or subsampling
seeds. It uses 20,000 deterministic repetitions, seed 20261002, and two-sided
familywise 95% percentile intervals Bonferroni-adjusted over both populations
and all comparators. Every lower bound must exceed zero. This operational
interval describes the declared sample panel; a small panel does not prove
universal dominance.

Each supporting entry records `dataset` and the identical
`candidate_provenance`. Synthetic `metrics` maps each tool to its metric/value
TSV and records `conditions`. Spike-in `metrics`, abundance `metrics`, and
decision `metrics` are tool-indexed TSV paths. Spike-in entries also record
`truth_kinds`. Synthetic/spike-in/abundance metrics retain the acceptance
validator's definitions and tolerances. Decision TSVs contain `gene_de_mcc`,
`isoform_switch_auprc`, and `dtu_reproducibility`; allowable losses are 0.02,
0.05, and 0.02 respectively. Undefined values do not count as evidence. Truth,
replicated conditions, and evaluation provenance must remain inspectable in
the originating panel artifacts.

The output records SHA-256 for every inspected artifact. It verifies internal
consistency against the declaration; metadata alone cannot prove that a human
or another process never inspected a hold-out sample.

## Current development evidence and candidate data

Reproduce the current development summary with:

```sh
python3 bench/validate_sota_evidence.py \
  --development-quality work/real-rnaseq-drr016127-1m-rescue-boundary-eval/metrics/assembly_quality.tsv \
  --development-quality work/real-rnaseq-drr016127-1m-v2-balanced-comparison/metrics/assembly_quality.tsv \
  --development-quality work/real-rnaseq-drr016127-1m-five-tool-20260727/metrics/assembly_quality.tsv \
  --failure-summary work/phase0-context-audit/real1m/h0/failure-attribution.summary.tsv \
  --candidate-tool rescue_boundary_p20 \
  --out work/sota-20261002/development-evidence.json
```

This succeeds as a **development summary**, always with
`sota_established=false`. The recorded candidate has 462 expressed bi90
recoveries and 77 chimera candidates. Its expressed recovery differences are
-148, -4, -131, and -2 against rnaSPAdes, RNA-Bloom, Trinity, and TransLiG;
chimera counts are respectively 73, 75, 45, and 26 higher. All five historical
quality rows use the same evaluation signature. Repeated current resource
evidence, a frozen independent panel, sample-level superiority intervals, and
all supporting panels from the frozen candidate remain unsupported.

[Candidate metadata](sota_holdout_candidates_2026-10-02.json) identifies six
unacquired public libraries from the data availability list of the
[CATS primary paper](https://www.nature.com/articles/s41467-026-72171-8).
ENA run records confirm paired RNA-seq, separate BioSample IDs, and exact
FASTQ checksums/byte sizes. Their strand protocols, actual read-length
distributions, development-ledger exclusion, depth plan, and execution budget
are still unverified. The draft cannot pass the checker as a frozen plan.
No read data was acquired for this preparation. Full retrieval totals about
19.394 decimal GB (18.06 GiB), excluding references, indexes, assemblies, and
scratch. With five tools and three repetitions, six samples mean 90 assembly
runs before evaluation or additional depth cases. Runtime is unmeasured;
fixed 1M measurements are insufficient to predict full-depth wall time.
