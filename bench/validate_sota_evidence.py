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
from pathlib import Path

try:
    from bench import validate_v2_acceptance as acceptance
except ModuleNotFoundError:
    import validate_v2_acceptance as acceptance


BASELINES = ("rnaspades", "rnabloom", "trinity", "translig")
CLAIM = "quality_preserving_resource_superiority_on_declared_panel"
BOOTSTRAP_SEED = 20261002
BOOTSTRAP_ITERATIONS = 20_000
SYNTHETIC_CONDITIONS = {
    "substitution", "indel", "uneven_coverage", "shared_exon", "paralog",
    "pcr_duplicates", "true_terminal", "one_sided_gap", "two_sided_gap", "ambiguous_phase",
}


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
        self.resource_runs(sample_id, self.file(sample["resource_runs"]), rows, candidate, baselines, provenance, input_signature)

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
                tokens = shlex.split(row["command"])
                if tool == candidate and not ("--engine=v2" in tokens or any(
                        tokens[i:i + 2] == ["--engine", "v2"] for i in range(len(tokens) - 1))):
                    raise ValueError("candidate resource command must explicitly select v2")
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
            self.resources.append({"sample": sample, "tool": tool, "repeats": len(tool_runs), **stats})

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
