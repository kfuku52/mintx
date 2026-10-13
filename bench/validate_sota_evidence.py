#!/usr/bin/env python3
"""Check frozen held-out evidence for quality-preserving resource superiority.

An acceptance pass is not a SOTA claim. This checker additionally requires a
declared independent panel, paired reciprocal-90 recovery sets, sample-level
superiority intervals, and repeated comparable resource measurements. It never
treats missing measurements or a development panel as successful evidence.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import random
import re
import shlex
import statistics
from datetime import datetime
from decimal import Decimal, InvalidOperation
from pathlib import Path

try:
    from bench import validate_v2_acceptance as acceptance
    from bench import evaluate_real_rnaseq_assemblies as evaluation
except ModuleNotFoundError:
    import validate_v2_acceptance as acceptance
    import evaluate_real_rnaseq_assemblies as evaluation


BASELINES = ("rnaspades", "rnabloom", "trinity", "translig")
CLAIM = "quality_preserving_resource_superiority_on_declared_panel"
BOOTSTRAP_SEED = 20261002
BOOTSTRAP_ITERATIONS = 20_000
SYNTHETIC_CONDITIONS = {
    "substitution", "indel", "uneven_coverage", "shared_exon", "paralog",
    "pcr_duplicates", "true_terminal", "one_sided_gap", "two_sided_gap", "ambiguous_phase",
}

# Freeze the CLI contract instead of silently dropping unrecognized options.
# These names are shared by the standalone v2 CLI and the main CLI's --v2-*.
V2_FLAGS = set("""balanced apply-active-regions apply-local-repair observed-edges
resolve-thread-gaps resolve-low-k-thread-gaps correct-primary-evidence correct-low-k-evidence preserve-phase-origins
protect-fragment-supported-weak-tips whole-path-witness
multi-k-rescue component-flow joint-path-cover fragment-competitive-prune
reciprocal-overlap-stitch spectral-correction no-spectral-correction
sparse-correction-recount no-adaptive-solid""".split())
V2_NUMBERS = set("""k min-len min-count rescue-min-count rescue-min-mean-quality buckets threads
bcec-insert-bin local-repair-k local-repair-max-candidate-bytes
fragment-validation-max-candidate-bytes fragment-validation-max-alignment-cells
fragment-validation-max-context-index-bytes fragment-validation-max-sites
fragment-validation-max-candidate-pair-refs read-store-seed-k read-store-syncmer-s
read-store-page-bytes read-store-max-read-len max-pair-bridge-hops max-pair-bridge-bases
max-pair-fragment-bases max-weak-tip-kmers dominant-edge-min-support dominant-edge-ratio
coverage-fallback-min coverage-fallback-ratio max-extension-unitigs thread-gap-max-states
low-k-thread-gap-max-states max-path-variants accumulated-low-k accumulated-min-unitig-coverage
accumulated-max-novel-run multi-k-rescue-min-read-support multi-k-rescue-min-pair-support
multi-k-boundary-min-pair-support adaptive-high-k adaptive-high-k-min-pair-support
component-flow-min-coverage component-flow-max-paths component-flow-max-non-dominant
component-flow-max-unsupported joint-path-cover-min-unique-support fragment-prune-min-abundance
overlap-stitch-min-overlap overlap-stitch-max-overlap overlap-stitch-min-novel corrected-min-count
correction-min-gain correction-min-solid-windows correction-max-weak-run correction-anchor-quality
correction-rescue-mean-quality correction-rescue-min-anchor-count adaptive-solid-correction-rate
adaptive-solid-min-count primary-min-confidence discovery-min-read-support discovery-min-pair-support
terminal-extension-iterations terminal-extension-min-support terminal-extension-dominance
terminal-extension-max-bases paired-terminal-extension-rounds paired-terminal-extension-min-mate-kmers""".split())
V2_PATHS = set("""tier-prefix low-k-gfa bcec-audit read-store active-regions local-repair
fragment-validation weak-tip-regions weak-tip-support-audit""".split())
V2_FLOATS = set("""dominant-edge-ratio coverage-fallback-min coverage-fallback-ratio
accumulated-min-unitig-coverage component-flow-min-coverage fragment-prune-min-abundance
adaptive-solid-correction-rate primary-min-confidence terminal-extension-dominance""".split())
COMMON_PATHS = {"left", "right", "long-read", "output", "report", "gfa", "work-dir"}
COMMON_FLAGS = {"keep-temps", "revcomp-left", "revcomp-right"}


def command_tokens(command: str | list[str]) -> list[str]:
    if isinstance(command, str):
        tokens = shlex.split(command)
    elif isinstance(command, list) and all(isinstance(token, str) for token in command):
        tokens = command[:]
    else:
        raise ValueError("command must be a shell-quoted string or an argv string array")
    if not tokens or any(not token for token in tokens):
        raise ValueError("nonempty executable and command arguments required")
    return tokens


def normalized_candidate_command(command: str | list[str]) -> dict[str, object]:
    """Normalize argv spelling and paths; retain every explicit semantic option.

    Defaults are bound by binary SHA, not inferred from the current checkout.
    A missing explicit option is deliberately different from a supplied default.
    """
    tokens = command_tokens(command)
    main = tokens[1:2] == ["assemble"]
    prefix = "v2-" if main else ""
    flags = {prefix + name for name in V2_FLAGS} | COMMON_FLAGS
    numbers = {prefix + name for name in V2_NUMBERS}
    paths = {prefix + name for name in V2_PATHS} | COMMON_PATHS
    if main:
        paths.add("component-confidence")
        numbers.add("max-bucket-kmers")
    else:
        paths.add("confidence")
        numbers.add("max-bucket-records")
    aliases = {"-1": "left", "-2": "right", "-o": "output"}
    if not main:
        aliases["-k"] = "k"
    options: dict[str, object] = {}
    i = 2 if main else 1
    while i < len(tokens):
        token = tokens[i]
        i += 1
        value = None
        if token.startswith("--"):
            name, separator, inline = token[2:].partition("=")
            if separator:
                value = inline
        elif token[:2] in aliases:
            name = aliases[token[:2]]
            if len(token) > 2:
                value = token[2:]
        else:
            raise ValueError(f"unknown candidate option or positional argument: {token!r}")
        if name not in flags | numbers | paths | ({"engine"} if main else set()):
            raise ValueError(f"unknown candidate option: --{name}")
        if name in options and name != "long-read":
            raise ValueError(f"duplicate candidate option: --{name}")
        if name in flags:
            if value is not None:
                raise ValueError(f"boolean candidate flag takes no value: --{name}")
            options[name] = True
            continue
        if value is None:
            if i >= len(tokens) or tokens[i].startswith("-"):
                raise ValueError(f"missing candidate option value: --{name}")
            value = tokens[i]
            i += 1
        if not value:
            raise ValueError(f"empty candidate option value: --{name}")
        if name in paths:
            # Preserve option presence (sidecars can add real work), mate roles,
            # and repeated long-read cardinality, while permitting relocation.
            if name == "long-read":
                options.setdefault(name, []).append("<PATH>")
            else:
                options[name] = "<PATH>"
        elif name in numbers:
            if name.removeprefix(prefix) not in V2_FLOATS and not re.fullmatch(r"\+?[0-9]+", value):
                raise ValueError(f"integer candidate option required: --{name}")
            try:
                number = Decimal(value)
            except InvalidOperation as error:
                raise ValueError(f"invalid candidate numeric option --{name}: {value!r}") from error
            if not number.is_finite() or number < 0:
                raise ValueError(f"finite nonnegative candidate option required: --{name}")
            options[name] = str(number.normalize())
        else:
            options[name] = value
    if main and options.get("engine") != "v2":
        raise ValueError("candidate command must explicitly select --engine v2")
    if "left" not in options or "output" not in options:
        raise ValueError("candidate command must include left input and output paths")
    return {"frontend": "main-assemble" if main else "standalone-v2", "options": options}


def candidate_configuration_sha256(command: str | list[str]) -> str:
    encoded = json.dumps(normalized_candidate_command(command), sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(encoded).hexdigest()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def timestamp(value: str) -> datetime:
    result = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if result.tzinfo is None:
        raise ValueError("timestamps must include a time zone")
    return result


def digest_string(value: str) -> str:
    if not re.fullmatch(r"[0-9a-f]{64}", value):
        raise ValueError(f"expected SHA-256, got {value!r}")
    return value


def population(path: Path) -> dict[str, tuple[int, bool]]:
    result = {}
    for row in acceptance.read_rows(path):
        name, length, expressed = row["transcript"], int(row["length"]), row["expressed"]
        if not name or name in result or length <= 0 or expressed not in {"0", "1"}:
            raise ValueError(f"invalid or duplicate population row in {path}: {row}")
        result[name] = (length, expressed == "1")
    if not result or not any(expressed for _, expressed in result.values()):
        raise ValueError(f"positive reference and TPM>=1 populations required: {path}")
    return result


def reciprocal90(path: Path, reference: dict[str, tuple[int, bool]]) -> set[str]:
    recovered: set[str] = set()
    with path.open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                raise ValueError(f"malformed PAF line {number} in {path}")
            qlen, qstart, qend = map(int, fields[1:4])
            tlen, tstart, tend, matches, block = map(int, fields[6:11])
            target = fields[5]
            if (not fields[0] or fields[4] not in {"+", "-"}
                    or target not in reference or reference[target][0] != tlen
                    or not 0 <= qstart < qend <= qlen or not 0 <= tstart < tend <= tlen
                    or not 0 <= matches <= block or block <= 0):
                raise ValueError(f"inconsistent PAF line {number} in {path}")
            if (block >= 100 and matches / block >= 0.95
                    and (qend - qstart) / qlen >= 0.90
                    and (tend - tstart) / tlen >= 0.90):
                recovered.add(target)
    return recovered


def paired_recovery(sample: str, baseline: str, candidate: set[str], external: set[str],
                    names: set[str], scope: str) -> dict[str, object]:
    candidate, external = candidate & names, external & names
    gained, lost = candidate - external, external - candidate
    return {
        "sample": sample, "baseline_tool": baseline, "scope": scope,
        "population": len(names), "candidate_recovered": len(candidate),
        "baseline_recovered": len(external), "intersection": len(candidate & external),
        "gained": len(gained), "lost": len(lost), "net_gain": len(gained) - len(lost),
        "recall_difference": (len(gained) - len(lost)) / len(names),
        "gained_transcripts": sorted(gained), "lost_transcripts": sorted(lost),
    }


def bootstrap_interval(values: list[float], *, comparisons: int,
                       iterations: int = BOOTSTRAP_ITERATIONS) -> dict[str, float | int]:
    if not values or any(not math.isfinite(value) for value in values):
        raise ValueError("finite paired sample differences required")
    rng = random.Random(BOOTSTRAP_SEED)
    n = len(values)
    means = sorted(sum(rng.choice(values) for _ in values) / n for _ in range(iterations))
    # Two-sided familywise 95% percentile intervals, Bonferroni adjusted over
    # both recovery populations and every declared external assembler.
    tail = 0.025 / comparisons
    lower = means[max(0, math.floor(tail * iterations))]
    upper = means[min(iterations - 1, math.ceil((1 - tail) * iterations) - 1)]
    return {"samples": n, "mean": statistics.mean(values), "lower": lower, "upper": upper,
            "familywise_confidence": 0.95, "comparisons": comparisons,
            "bootstrap_iterations": iterations, "bootstrap_seed": BOOTSTRAP_SEED}


class EvidenceCheck:
    def __init__(self, manifest: Path):
        self.manifest = manifest.resolve()
        self.root = self.manifest.parent
        self.checks: list[dict[str, object]] = []
        self.errors: list[str] = []
        self.artifacts: dict[str, str] = {}
        self.paired: list[dict[str, object]] = []
        self.intervals: list[dict[str, object]] = []
        self.resources: list[dict[str, object]] = []
        self.panel_specification: dict[str, object] = {}
        self.candidate_configuration: dict[str, object] = {}

    def file(self, value: str) -> Path:
        path = (self.root / value).resolve()
        if not path.is_file():
            raise ValueError(f"missing evidence file: {path}")
        if str(path) not in self.artifacts:
            self.artifacts[str(path)] = sha256(path)
        return path

    def check(self, scope: str, name: str, passed: bool, observed: object, required: str) -> None:
        self.checks.append({"scope": scope, "check": name, "passed": passed,
                            "observed": observed, "requirement": required})

    def gates(self, gates: list[acceptance.Gate]) -> None:
        for gate in gates:
            self.check(f"{gate.panel}:{gate.dataset}", gate.metric, gate.passed,
                       {"baseline": gate.baseline, "candidate": gate.candidate}, gate.requirement)

    def guarded(self, scope: str, operation) -> None:
        try:
            operation()
        except (ValueError, TypeError, KeyError, OSError, SystemExit) as error:
            self.errors.append(f"{scope}: {error}")

    def run(self) -> dict[str, object]:
        self.guarded("manifest", self.validate)
        failures = [check for check in self.checks if not check["passed"]]
        status = "insufficient_evidence" if self.errors else "pass" if self.checks and not failures else "fail"
        return {"status": status, "sota_established": status == "pass", "claim_scope": CLAIM,
                "checks": self.checks, "failures": failures, "errors": self.errors,
                "paired_recovery": self.paired, "sample_intervals": self.intervals,
                "resource_repeats": self.resources, "artifact_sha256": self.artifacts,
                "panel_specification": self.panel_specification,
                "candidate_configuration": self.candidate_configuration,
                "limitations": [
                    "Hold-out status and biological independence are checked against a frozen declaration; metadata alone cannot prove they were never inspected.",
                    "Reference-assisted bi90 and genome chimera screens are operational diagnostics, not complete biological truth.",
                    "Sample bootstrap intervals describe the declared panel; they do not establish universal dominance across all transcriptomes.",
                ]}

    def validate(self) -> None:
        manifest = json.loads(self.file(str(self.manifest)).read_text())
        if manifest.get("schema_version") != 1 or manifest.get("claim_scope") != CLAIM:
            raise ValueError("schema_version=1 and the declared claim_scope required")
        candidate = manifest["candidate_tool"]
        baselines = manifest["baseline_tools"]
        if (not candidate or candidate in baselines or len(baselines) != len(set(baselines))
                or not set(BASELINES) <= set(baselines)):
            raise ValueError(f"distinct candidate and all four external assemblers required: {BASELINES}")
        provenance = manifest["candidate_provenance"]
        if provenance["engine"] != "v2" or not provenance["source_revision"]:
            raise ValueError("v2 engine and source revision required")
        for key in ("binary_sha256", "configuration_sha256"):
            digest_string(provenance[key])
        if candidate_configuration_sha256(provenance["candidate_command"]) != provenance["configuration_sha256"]:
            raise ValueError("frozen configuration hash does not match the normalized candidate command")
        self.candidate_configuration = normalized_candidate_command(provenance["candidate_command"])
        plan_path = self.file(manifest["holdout_plan"])
        if sha256(plan_path) != digest_string(manifest["holdout_plan_sha256"]):
            raise ValueError("holdout declaration hash mismatch")
        plan = json.loads(plan_path.read_text())
        specification = plan["panel_specification"]
        self.panel_specification = specification
        for field in ("minimum_independent_samples", "minimum_species", "minimum_read_lengths",
                      "minimum_strand_protocols", "minimum_full_depth_samples"):
            if not isinstance(specification[field], int) or specification[field] < 1:
                raise ValueError(f"positive integer panel requirement required: {field}")
        if specification["minimum_independent_samples"] < 2 or specification["minimum_species"] < 2:
            raise ValueError("cross-sample multi-species claim requires multiple independent samples and species")
        group_minimums = specification["minimum_samples_per_organism_group"]
        if not isinstance(group_minimums, dict) or any(
                not key or not isinstance(value, int) or value < 1 for key, value in group_minimums.items()):
            raise ValueError("organism-group minimums must be a mapping of names to positive integers")
        required_conditions = specification["required_synthetic_conditions"]
        required_spikes = specification["required_spike_truth_kinds"]
        if (not required_conditions or not isinstance(required_conditions, list)
                or not set(required_conditions) <= SYNTHETIC_CONDITIONS
                or not required_spikes or not isinstance(required_spikes, list)
                or any(not isinstance(kind, str) or not kind for kind in required_spikes)):
            raise ValueError("declare supported synthetic mechanisms and spike-in truth kinds in the frozen specification")
        frozen = timestamp(plan["frozen_at"])
        if plan["candidate_provenance"] != provenance:
            raise ValueError("candidate differs from the frozen candidate")
        declared = plan["samples"]
        ids = [sample["sample_id"] for sample in declared]
        bio_ids = [sample["biological_sample_id"] for sample in declared]
        accessions = [run for sample in declared for run in sample["accessions"]]
        if (len(ids) != len(set(ids)) or len(bio_ids) != len(set(bio_ids))
                or len(accessions) != len(set(accessions))):
            raise ValueError("sample IDs, biological samples, and accessions must be independent; subsampling seeds are not samples")
        if (not ids or any(not value for value in ids + bio_ids + accessions)
                or any(not sample["accessions"] for sample in declared)):
            raise ValueError("nonempty sample, biological sample, and accession identities required")
        development = plan["development_biological_samples"]
        development_runs = plan["development_accessions"]
        if not development or not development_runs:
            raise ValueError("declare the development sample and accession ledger")
        self.check("panel", "unused_biological_samples", not set(bio_ids) & set(development),
                   sorted(set(bio_ids) & set(development)), "no biological sample in the development ledger")
        self.check("panel", "unused_accessions", not set(accessions) & set(development_runs),
                   sorted(set(accessions) & set(development_runs)), "no accession in the development ledger")
        groups = {kind: sum(sample["organism_group"] == kind for sample in declared) for kind in group_minimums}
        species = {sample["species"] for sample in declared}
        self.check("panel", "independent_sample_coverage",
                   len(ids) >= specification["minimum_independent_samples"]
                   and len(species) >= specification["minimum_species"]
                   and all(groups[kind] >= count for kind, count in group_minimums.items()),
                   {"samples": len(ids), "species": len(species), "organism_groups": groups},
                   f"meet the frozen panel specification: {specification}")
        protocols = {sample["strand_protocol"] for sample in declared}
        lengths = {sample["read_length"] for sample in declared}
        if (not protocols <= {"unstranded", "forward", "reverse"}
                or any(not isinstance(length, int) or length <= 0 for length in lengths)
                or any(not sample["species"] or sample["depth"] not in {"full", "subsample"} for sample in declared)):
            raise ValueError("verified species, positive read lengths, strand protocols, and depth required")
        self.check("panel", "protocol_coverage",
                   len(protocols) >= specification["minimum_strand_protocols"] and len(lengths) >= specification["minimum_read_lengths"],
                   {"strand_protocols": sorted(protocols), "read_lengths": sorted(lengths)},
                   "meet read-length and strand-protocol coverage in the frozen panel specification")
        full_depth = [sample["sample_id"] for sample in declared if sample["depth"] == "full"]
        self.check("panel", "full_depth", len(full_depth) >= specification["minimum_full_depth_samples"],
                   full_depth, "meet full-depth sample coverage in the frozen panel specification")
        observed = manifest["real"]
        declarations = {sample["sample_id"]: sample for sample in declared}
        observed_ids = [sample["sample_id"] for sample in observed]
        self.check("panel", "all_declared_samples", len(observed_ids) == len(set(observed_ids)) and set(observed_ids) == set(ids),
                   sorted(observed_ids), "evaluate every declared sample exactly once")
        seen_inputs: set[str] = set()
        for sample in observed:
            self.guarded(f"real:{sample.get('sample_id', '?')}",
                         lambda sample=sample: self.real(sample, declarations, frozen, candidate, baselines, provenance, seen_inputs))
        for evidence in ("synthetic", "spike_in", "abundance", "decision"):
            entries = manifest.get(evidence, [])
            if not entries:
                self.errors.append(f"missing mandatory {evidence} evidence")
            for entry in entries:
                self.guarded(evidence, lambda entry=entry, evidence=evidence:
                             self.supporting(evidence, entry, candidate, baselines, provenance))
        conditions = {condition for entry in manifest.get("synthetic", []) for condition in entry.get("conditions", [])}
        self.check("synthetic", "mechanism_coverage", set(required_conditions) <= conditions,
                   sorted(conditions), "truth-known tests cover all declared correction, gap, repeat, and phase mechanisms")
        spike_truth = {kind for entry in manifest.get("spike_in", []) for kind in entry.get("truth_kinds", [])}
        self.check("spike-in", "declared_truth_coverage", set(required_spikes) <= spike_truth,
                   sorted(spike_truth), "cover spike-in truth kinds required by the frozen specification")
        for baseline in baselines:
            for scope in ("reference", "expressed"):
                values = [float(row["recall_difference"]) for row in self.paired
                          if row["baseline_tool"] == baseline and row["scope"] == scope]
                if len(values) != len(ids):
                    self.errors.append(f"missing paired independent samples for {baseline}:{scope}")
                    continue
                interval = bootstrap_interval(values, comparisons=2 * len(baselines))
                self.intervals.append({"baseline_tool": baseline, "scope": scope, **interval})
                self.check(f"superiority:{baseline}", f"{scope}_bi90_interval", interval["lower"] > 0,
                           interval, "familywise 95% sample bootstrap lower bound > 0")

    def real(self, sample: dict, declarations: dict, frozen: datetime, candidate: str, baselines: list[str],
             provenance: dict, seen_inputs: set[str]) -> None:
        sample_id = sample["sample_id"]
        declared = declarations[sample_id]
        if (sample["biological_sample_id"] != declared["biological_sample_id"]
                or sorted(sample["accessions"]) != sorted(declared["accessions"])):
            raise ValueError("evaluated sample identity differs from the frozen declaration")
        if timestamp(sample["evaluation_started_at"]) <= frozen:
            raise ValueError("hold-out evaluation must start after freezing the candidate and panel")
        input_signature = digest_string(sample["input_signature"])
        if input_signature in seen_inputs:
            raise ValueError("identical inputs must not be counted as independent samples")
        seen_inputs.add(input_signature)
        comparison = self.file(sample["comparison"])
        rows = acceptance.index_tools(comparison)
        for tool in [candidate, *baselines]:
            acceptance.require_tool(rows, tool, comparison)
        signatures = {digest_string(rows[tool]["evaluation_signature"]) for tool in [candidate, *baselines]}
        if len(signatures) != 1:
            raise ValueError("quality evaluation inputs/configuration differ between compared tools")
        evaluation_inputs = self.evaluation_protocol(self.file(sample["evaluation_inputs"]))
        if signatures != {evaluation.manifest_signature(evaluation_inputs)}:
            raise ValueError("quality row signature differs from its actual evaluation input document")
        raw_identity = "paired-read-sha256:" + evaluation.manifest_signature({
            "paired_reads": sorted(evaluation_inputs[name]["sha256"] for name in ("left", "right"))})
        if raw_identity in seen_inputs:
            raise ValueError("identical raw paired-read bytes must not be counted as independent samples")
        seen_inputs.add(raw_identity)
        for baseline in baselines:
            self.gates(acceptance.real_gates(comparison, baseline, candidate))
        ref = population(self.file(sample["population"]))
        names = set(ref)
        expressed = {name for name, (_, is_expressed) in ref.items() if is_expressed}
        recovered = {}
        for tool in [candidate, *baselines]:
            recovered[tool] = reciprocal90(self.file(sample["pafs"][tool]), ref)
            for scope, selected, denominator in (
                ("reference", names, "reference_transcripts"),
                ("expressed", expressed, "expressed_tpm1_transcripts"),
            ):
                count = len(recovered[tool] & selected)
                rate = count / len(selected)
                self.check(f"real:{sample_id}:{tool}", f"{scope}_recovery_reproduced",
                           acceptance.number(rows[tool], denominator) == len(selected)
                           and acceptance.number(rows[tool], f"{scope}_bidirectional_90_recovered") == count
                           and abs(acceptance.number(rows[tool], f"{scope}_bidirectional_90_recall") - rate) <= 1e-8,
                           {"population": len(selected), "recovered": count, "recall": rate},
                           "reciprocal90 PAF sets reproduce table counts, rates, and denominators")
        for baseline in baselines:
            for scope, selected in (("reference", names), ("expressed", expressed)):
                self.paired.append(paired_recovery(sample_id, baseline, recovered[candidate], recovered[baseline], selected, scope))
        quality_execution = self.execution(self.file(sample["candidate_execution"]), candidate, provenance, input_signature)
        quality_assembly = self.file(rows[candidate]["assembly"])
        quality_hash = digest_string(rows[candidate]["assembly_sha256"])
        if self.artifacts[str(quality_assembly)] != quality_hash or quality_execution["assembly_sha256"] != quality_hash:
            raise ValueError("quality assembly differs from the actual candidate producer output")
        self.resource_runs(sample_id, self.file(sample["resource_runs"]), rows, candidate, baselines, provenance, input_signature)

    def evaluation_protocol(self, path: Path) -> dict:
        document = json.loads(path.read_text())
        if not isinstance(document, dict) or not isinstance(document.get("inputs"), dict):
            raise ValueError("actual core evaluation input document required")
        inputs = document["inputs"]
        if (document.get("evaluation_schema_version") != evaluation.EVALUATION_SCHEMA_VERSION
                or inputs.get("evaluation_schema_version") != evaluation.EVALUATION_SCHEMA_VERSION):
            raise ValueError(f"current evaluation schema {evaluation.EVALUATION_SCHEMA_VERSION} required")
        expected = {"reference": list(evaluation.REFERENCE_ALIGNMENT_OPTIONS),
                    "genome_index": list(evaluation.GENOME_INDEX_OPTIONS),
                    "genome": list(evaluation.GENOME_ALIGNMENT_OPTIONS), "remap": ["-k", "1"]}
        if inputs.get("alignment_parameters") != expected:
            raise ValueError("quality reference, unstranded genome and matching index/remap options required")
        for name in ("skip_reference", "skip_chimera", "skip_remap"):
            if inputs.get(name) is not False:
                raise ValueError(f"required quality stage cannot be skipped: {name}")
        for name in ("left", "right", "reference_cdna", "reference_genome", "reference_gtf", "salmon_quant",
                     "minimap2", "bowtie2", "bowtie2_build"):
            identity = inputs.get(name)
            if (not isinstance(identity, dict) or identity.get("missing")
                    or not isinstance(identity.get("path"), str) or not identity["path"]
                    or type(identity.get("size")) is not int or identity["size"] <= 0):
                raise ValueError(f"nonempty quality input/tool identity required: {name}")
            digest_string(identity["sha256"])
        if digest_string(document["evaluation_signature"]) != evaluation.manifest_signature(inputs):
            raise ValueError("evaluation input document signature does not reproduce its content")
        return inputs

    def execution(self, path: Path, tool: str, provenance: dict, input_signature: str) -> dict:
        record = json.loads(path.read_text())
        if not isinstance(record, dict):
            raise ValueError("execution record must be a JSON object")
        if record["status"] != "ok" or record["tool"] != tool or record["input_signature"] != input_signature:
            raise ValueError(f"completed matching execution record required for {tool}")
        digest_string(record["binary_sha256"])
        if provenance:
            # The caller passes provenance only for candidate executions.
            if (record["binary_sha256"] != provenance["binary_sha256"]
                    or candidate_configuration_sha256(record["command"]) != provenance["configuration_sha256"]):
                raise ValueError("actual candidate execution differs from frozen binary/configuration")
        if "inner" in record:
            observed = record["inner"]
            if not isinstance(observed, dict) or observed.get("status") != "ok":
                raise ValueError("inner execution record must confirm successful completion")
            if provenance:
                if candidate_configuration_sha256(observed["command"]) != provenance["configuration_sha256"]:
                    raise ValueError("observed inner candidate command differs from frozen configuration")
            elif command_tokens(observed["command"]) != command_tokens(record["command"]):
                raise ValueError("observed inner command differs from the execution record")
        assembly = self.file(record["assembly"])
        if self.artifacts[str(assembly)] != digest_string(record["assembly_sha256"]):
            raise ValueError("execution assembly hash mismatch")
        return record

    def resource_runs(self, sample: str, path: Path, comparison: dict, candidate: str,
                      baselines: list[str], provenance: dict, input_signature: str) -> None:
        runs = acceptance.read_rows(path)
        selected = {candidate, *baselines}
        runs = [row for row in runs if row.get("tool") in selected]
        identities = [(row["tool"], row["replicate"]) for row in runs]
        if len(identities) != len(set(identities)):
            raise ValueError("duplicate resource run identities")
        environments = {digest_string(row["environment_signature"]) for row in runs}
        threads = {int(row["threads"]) for row in runs}
        if len(environments) != 1 or len(threads) != 1 or min(threads) <= 0:
            raise ValueError("same environment and positive thread cap required for all compared repeats")
        for tool in [candidate, *baselines]:
            tool_runs = [row for row in runs if row["tool"] == tool]
            if len(tool_runs) < 3:
                raise ValueError(f"at least three resource repeats required for {tool}")
            hashes = {digest_string(row["binary_sha256"]) for row in tool_runs}
            if len(hashes) != 1 or (tool == candidate and hashes != {provenance["binary_sha256"]}):
                raise ValueError(f"resource run binary differs for {tool}")
            for row in tool_runs:
                if row.get("status") != "ok" or row["input_signature"] != input_signature or not row["command"]:
                    raise ValueError(f"completed comparable resource run required for {tool}")
                if tool == candidate:
                    if candidate_configuration_sha256(row["command"]) != provenance["configuration_sha256"]:
                        raise ValueError("candidate resource command differs from frozen configuration")
                    record = self.execution(self.file(row["run_record"]), tool, provenance, input_signature)
                else:
                    record = self.execution(self.file(row["run_record"]), tool, {}, input_signature)
                    if command_tokens(record["command"]) != command_tokens(row["command"]):
                        raise ValueError(f"resource command differs from actual execution for {tool}")
                if (str(record["replicate"]) != row["replicate"] or record["binary_sha256"] != row["binary_sha256"]
                        or record["environment_signature"] != row["environment_signature"]):
                    raise ValueError(f"resource row differs from its execution record for {tool}")
                assembly = self.file(comparison[tool]["assembly"])
                quality_hash = digest_string(comparison[tool]["assembly_sha256"])
                if self.artifacts[str(assembly)] != quality_hash or record["assembly_sha256"] != quality_hash:
                    raise ValueError(f"resource output differs from the quality-evaluated assembly for {tool}")
                measured = {name: str(value) for name, value in record.items()}
                record_ram = (acceptance.number(measured, "peak_ram_gib") if "peak_ram_gib" in record
                              else acceptance.number(measured, "peak_rss_bytes") / 2**30)
                if (not math.isclose(acceptance.number(measured, "seconds"), acceptance.number(row, "seconds"), rel_tol=1e-8)
                        or not math.isclose(record_ram, acceptance.number(row, "peak_ram_gib"), rel_tol=1e-8)):
                    raise ValueError(f"resource measurements differ from actual execution for {tool}")
            stats = {}
            for field, summary_field in (("seconds", "assembly_seconds"), ("peak_ram_gib", "peak_ram_gib")):
                values = [acceptance.number(row, field) for row in tool_runs]
                if min(values) <= 0:
                    raise ValueError("positive resource measurements required")
                median = statistics.median(values)
                self.check(f"resources:{sample}:{tool}", f"{field}_median_reproduced",
                           math.isclose(median, acceptance.number(comparison[tool], summary_field), rel_tol=1e-5, abs_tol=1e-6),
                           median, "comparison table uses the median of comparable completed repeats")
                stats[field] = {"median": median, "min": min(values), "max": max(values)}
            self.resources.append({"sample": sample, "tool": tool, "repeats": len(tool_runs),
                                   "assembly_sha256": quality_hash,
                                   "candidate_configuration_sha256": provenance["configuration_sha256"] if tool == candidate else None,
                                   **stats})

    def supporting(self, evidence: str, entry: dict, candidate: str, baselines: list[str], provenance: dict) -> None:
        if entry["candidate_provenance"] != provenance:
            raise ValueError("supporting panels must use the frozen v2 candidate, not legacy results")
        if evidence == "synthetic":
            candidate_path = self.file(entry["metrics"][candidate])
            for baseline in baselines:
                self.gates(acceptance.synthetic_gates(f"{entry['dataset']}:vs:{baseline}", self.file(entry["metrics"][baseline]), candidate_path))
            return
        path = self.file(entry["metrics"])
        for baseline in baselines:
            if evidence == "spike_in":
                self.gates(acceptance.spike_in_gates(path, baseline, candidate))
            elif evidence == "abundance":
                self.gates(acceptance.abundance_gates(path, baseline, candidate))
            else:
                rows = acceptance.index_tools(path)
                external = acceptance.require_tool(rows, baseline, path)
                current = acceptance.require_tool(rows, candidate, path)
                self.gates([acceptance.lower_row_gate("decision", f"{entry['dataset']}:vs:{baseline}", metric,
                           external, current, tolerance) for metric, tolerance in (
                               ("gene_de_mcc", 0.02), ("isoform_switch_auprc", 0.05), ("dtu_reproducibility", 0.02))])


def development_summary(quality_paths: list[Path], failure_path: Path, candidate: str, baselines: list[str]) -> dict[str, object]:
    rows = {}
    for path in quality_paths:
        indexed = acceptance.index_tools(path)
        if rows.keys() & indexed.keys():
            raise ValueError("duplicate tool across development quality tables")
        rows.update(indexed)
    current = acceptance.require_tool(rows, candidate, quality_paths[0])
    failures = acceptance.read_rows(failure_path)
    if len(failures) != 1:
        raise ValueError("one-row failure-attribution summary required")
    gaps = []
    for baseline in baselines:
        external = acceptance.require_tool(rows, baseline, quality_paths[0])
        gaps.append({"baseline_tool": baseline, **{
            metric: {"candidate": acceptance.number(current, metric), "baseline": acceptance.number(external, metric),
                     "candidate_minus_baseline": acceptance.number(current, metric) - acceptance.number(external, metric)}
            for metric in ("reference_bidirectional_90_recovered", "expressed_bidirectional_90_recovered",
                           "chimera_candidate_sequences", "splice_junction_precision", "expressed_splice_junction_recall",
                           "remap_proper_pair_rate")}})
    return {"status": "development_only", "sota_established": False, "candidate_tool": candidate,
            "candidate_assembly_sha256": current.get("assembly_sha256", ""),
            "evaluation_signatures": {tool: rows[tool].get("evaluation_signature", "") for tool in [candidate, *baselines]},
            "gaps": gaps, "paired_development_attribution": failures[0],
            "artifact_sha256": {str(path.resolve()): sha256(path) for path in [*quality_paths, failure_path]},
            "missing_for_sota": ["frozen independent hold-out panel", "sample-level superiority intervals",
                                 "comparable repeated resource evidence", "all frozen-candidate supporting panels"]}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--manifest", type=Path)
    mode.add_argument("--development-quality", type=Path, action="append")
    parser.add_argument("--failure-summary", type=Path)
    parser.add_argument("--candidate-tool", default="mintx-v2")
    parser.add_argument("--baseline-tool", action="append", default=[])
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args(argv)
    if args.manifest:
        summary = EvidenceCheck(args.manifest).run()
    else:
        if not args.failure_summary:
            parser.error("--development-quality requires --failure-summary")
        summary = development_summary(args.development_quality, args.failure_summary, args.candidate_tool,
                                      args.baseline_tool or list(BASELINES))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(args.out)
    return 0 if summary["status"] in {"pass", "development_only"} else 1


if __name__ == "__main__":
    raise SystemExit(main())
