#!/usr/bin/env python3
"""Freeze and execute native Linux RNA benchmarks without changing the Mac runner."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import inspect
import json
import math
import os
from pathlib import Path
import random
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import time
import uuid

import linux_rnaseq_benchmark_inner as inner
import validate_sota_evidence as sota_evidence

CPU_CAP = 8
MEMORY_LIMIT_BYTES = 7 * 2**30
TOOL_MEMORY_GB = 6
CACHE_POLICY = "full-input-SHA-verification-before-each-timed-command; warm input cache; fresh container/work directory"
EXTERNAL_TOOLS = ["rnaspades", "rnabloom", "trinity", "translig"]
TOOL_ENVIRONMENT = {"rnabloom": {"JAVA_TOOL_OPTIONS": "-Xmx6g"}}


def canonical_sha(value: object) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def load_json(path: Path) -> object:
    return json.loads(path.read_text())


def inside(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except ValueError:
        return False


def require_sha(value: str) -> str:
    if not re.fullmatch(r"[0-9a-f]{64}", value):
        raise ValueError("SHA256 must be 64 lowercase hexadecimal characters")
    return value


def import_runner(path: Path):
    spec = importlib.util.spec_from_file_location("linux_rna_existing_contract", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def external_specs(repo: Path, left: Path, right: Path, work_root: Path) -> list[object]:
    runner = import_runner(repo / "bench/run_real_rnaseq_assemblers.py")
    # Unselected MinTx specs still need constructor arguments; zero/off values
    # here never change the selected external commands.
    kwargs = {name: 0 for name, parameter in inspect.signature(runner.build_specs).parameters.items()
              if parameter.default is inspect.Parameter.empty and name.startswith("v2_")}
    kwargs.update(v2_path_profile="single", v2_local_refinement_mode="off")
    kwargs.update(selected=EXTERNAL_TOOLS, repo=repo, env_bin=Path("/opt/bench/bin"),
                  left=left, right=right, mintx_bin=Path("/opt/mintx/bin/mintx"),
                  work_root=work_root, threads=CPU_CAP, memory_gb=TOOL_MEMORY_GB,
                  translig_bin=Path("/opt/TransLiG_1.3/TransLiG"))
    return runner.build_specs(**kwargs)


def candidate_spec(template: Path, left: Path, right: Path, work: Path) -> dict[str, object]:
    value = load_json(template)
    argv = list(value["native_argv"] if isinstance(value, dict) else value)
    if argv[:2] == ["/usr/bin/time", "-l"]:
        argv = argv[2:]
    if len(argv) < 2 or argv[1] != "assemble":
        raise ValueError("MinTx template must be an assembly argv")
    if argv.count("--engine") != 1 or argv[argv.index("--engine"):argv.index("--engine") + 2] != ["--engine", "v2"]:
        raise ValueError("MinTx template must explicitly select --engine v2")
    for flag, expected in [("--left", str(left)), ("--right", str(right)), ("--v2-threads", "8")]:
        if argv.count(flag) != 1 or argv[argv.index(flag):argv.index(flag) + 2] != [flag, expected]:
            raise ValueError("MinTx template has different " + flag)
    if argv.count("--revcomp-right") != 1:
        raise ValueError("declared development profile requires --revcomp-right")
    argv[0] = "/opt/mintx/bin/mintx"
    # Rewrite declared output-bearing options only; never rewrite input paths.
    mapping = {"--output": "assembly.fa", "--report": "report.tsv",
               "--component-confidence": "confidence.tsv", "--v2-tier-prefix": "tier",
               "--gfa": "graph.gfa", "--work-dir": "tmp"}
    for flag, name in mapping.items():
        if flag in argv:
            if argv.count(flag) != 1 or argv.index(flag) + 1 >= len(argv):
                raise ValueError("MinTx template requires one output path for " + flag)
            argv[argv.index(flag) + 1] = str(work / name)
        elif flag in {"--output", "--report", "--work-dir"}:
            raise ValueError("MinTx template requires " + flag)
    for flag in ["--v2-read-store", "--v2-active-regions", "--v2-local-repair",
                 "--v2-fragment-validation", "--v2-weak-tip-regions"]:
        if flag in argv:
            raise ValueError("this adapter's declared v3 off profile forbids " + flag)
    return {"command": argv, "assembly_candidates": [str(work / "assembly.fa")],
            "version_command": ["/opt/mintx/bin/mintx", "--version"]}


def known_input(path: Path, manifest: object) -> dict[str, object]:
    entries = manifest.get("inputs", manifest) if isinstance(manifest, dict) else manifest
    if isinstance(entries, dict):
        entries = [entries[name] for name in ["left", "right"] if entries.get(name)]
    matches = [item for item in entries if Path(item["path"]).resolve() == path]
    if len(matches) != 1:
        raise ValueError("input must occur exactly once in prior verified input manifest: " + str(path))
    result = {"path": str(path), "sha256": require_sha(matches[0]["sha256"]), "size": path.stat().st_size}
    if "size" in matches[0] and matches[0]["size"] != result["size"]:
        raise ValueError("declared input size changed: " + str(path))
    return result


def schedule(tools: list[str], repetitions: int, warmups: int, seed: int) -> list[dict[str, object]]:
    ordered = tools[:]
    random.Random(seed).shuffle(ordered)
    result = []
    for phase, count in [("warmup", warmups), ("measured", repetitions)]:
        for replicate in range(1, count + 1):
            shift = (replicate - 1) % len(ordered)
            for tool in ordered[shift:] + ordered[:shift]:
                result.append({"tool": tool, "phase": phase, "replicate": replicate})
    return result


def run_profile(mode: str, selected: str, candidate: str, repetitions: int | None,
                warmups: int | None) -> tuple[list[str], int, int]:
    declared = [part.strip() for part in selected.split(",") if part.strip()]
    if mode == "mechanism":
        if len(declared) != 1 or declared[0] not in EXTERNAL_TOOLS:
            raise ValueError("mechanism mode requires exactly one external tool")
        repetitions = 0 if repetitions is None else repetitions
        warmups = 1 if warmups is None else warmups
        if repetitions != 0 or warmups != 1:
            raise ValueError("mechanism mode is one warmup and zero comparable resource repeats")
        return declared, repetitions, warmups
    tools = [candidate, *EXTERNAL_TOOLS]
    if declared and (len(declared) != len(tools) or set(declared) != set(tools)):
        raise ValueError("benchmark profile requires the declared five tools")
    repetitions = 3 if repetitions is None else repetitions
    warmups = 1 if warmups is None else warmups
    if repetitions < 3 or warmups < 1:
        raise ValueError("benchmark profile requires at least three repeats and one warmup")
    return tools, repetitions, warmups


def prepare(args: argparse.Namespace) -> Path:
    repo = args.repo.resolve()
    parent = args.output_parent.resolve()
    left, right = args.left.resolve(), args.right.resolve()
    if not inside(parent, repo / "work") or any(not inside(path, repo) for path in [left, right]):
        raise ValueError("outputs must be within repo/work and inputs within the read-only repository mount")
    if left == right:
        raise ValueError("paired inputs must differ")
    tools, repetitions, warmups = run_profile(args.run_mode, args.tools, args.candidate_tool,
                                             args.repetitions, args.warmups)
    if args.timeout_seconds < 0 or not math.isfinite(args.timeout_seconds):
        raise ValueError("finite nonnegative timeout required")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.candidate_tool) or args.candidate_tool in EXTERNAL_TOOLS:
        raise ValueError("invalid or colliding candidate tool label")
    env_dir = args.environment_dir.resolve()
    inspection = load_json(env_dir / "environment-inspection.json")
    smoke = load_json(env_dir / "smoke/native-smoke.json")
    launch = load_json(env_dir / "external-launch-plan.json")
    image_id = inspection["image"]["Id"]
    if not re.fullmatch(r"sha256:[0-9a-f]{64}", image_id):
        raise ValueError("immutable image ID required, not a tag")
    if inspection["image"]["Architecture"] != "arm64" or inspection["image"]["Os"] != "linux":
        raise ValueError("declared environment must be native Linux ARM64")
    if launch["image_id"] != image_id:
        raise ValueError("binary identities were recorded from a different image")
    source = smoke["source_manifest"]
    require_sha(source["source_tree_sha256"])
    if Path(source["source_snapshot"]).name != "refinements-v3":
        raise ValueError("this off-profile adapter requires the fixed refinements-v3 snapshot; prepare another explicit profile for v5")
    inputs = [known_input(path, load_json(args.input_manifest)) for path in [left, right]]
    candidate_binary = next(x for x in smoke["executables"] if x["path"] == "/opt/mintx/bin/mintx")
    identities = {name: launch["binary_identities"][name] for name in EXTERNAL_TOOLS}
    identities[args.candidate_tool] = {
        "binary_sha256": require_sha(candidate_binary["sha256"]),
        "files": [{"path": candidate_binary["path"], "sha256": candidate_binary["sha256"]}],
    }
    versions = {}
    for name, probe_name in [(args.candidate_tool, "mintx_version"), ("rnaspades", "rnaspades_version"),
                             ("rnabloom", "rnabloom_version"), ("trinity", "trinity_version"),
                             ("translig", "translig_version")]:
        probe = next(p for p in smoke["probes"] if p["name"] == probe_name)
        path = env_dir / "smoke" / probe["stdout_file"]
        if inner.sha256_file(path) != probe["stdout_sha256"]:
            raise ValueError("version smoke cache changed: " + name)
        versions[name] = next((line.strip() for line in path.read_text().splitlines() if line.strip()), "")
    now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    root = parent / (now + "-v3-" + uuid.uuid4().hex[:12])
    root.mkdir(parents=True, exist_ok=False)
    for directory in ["metrics", "assemblies", "runs", "logs", "quality"]:
        (root / directory).mkdir()
    scripts = {str(repo / "bench" / name): inner.sha256_file(repo / "bench" / name)
               for name in ["run_linux_rnaseq_benchmark.py", "linux_rnaseq_benchmark_inner.py",
                            "run_real_rnaseq_assemblers.py", "evaluate_real_rnaseq_assemblies.py"]}
    normalized_work = Path("/DECLARED_WORK")
    external = external_specs(repo, left, right, normalized_work)
    normalized = {entry.name: entry.command for entry in external}
    normalized[args.candidate_tool] = candidate_spec(args.mintx_command_template, left, right, normalized_work / args.candidate_tool)["command"]
    candidate_configuration = normalized[args.candidate_tool][:]
    for flag, token in [("--left", "<LEFT>"), ("--right", "<RIGHT>")]:
        candidate_configuration[candidate_configuration.index(flag) + 1] = token
    for flag in ["--output", "--report", "--component-confidence", "--v2-tier-prefix", "--gfa", "--work-dir"]:
        if flag in candidate_configuration:
            candidate_configuration[candidate_configuration.index(flag) + 1] = "<" + flag[2:].upper() + ">"
    environment = {
        "image_id": image_id, "platform": "linux/arm64", "cpu_cap": CPU_CAP,
        "memory_limit_bytes": MEMORY_LIMIT_BYTES, "swap_limit_bytes": 0,
        "tool_memory_gb": TOOL_MEMORY_GB, "docker_vm": inspection["server"],
        "tool_environment": TOOL_ENVIRONMENT,
        "environment_lock_sha256": smoke["environment-explicit.lock_sha256"],
        "cache_policy": CACHE_POLICY, "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC,
        "observer_sha256": scripts[str(repo / "bench/linux_rnaseq_benchmark_inner.py")],
    }
    config = {"environment": environment, "source_tree_sha256": source["source_tree_sha256"],
              "inputs": inputs, "commands": normalized, "seed": args.seed,
              "run_mode": args.run_mode, "tools": tools,
              "repetitions": repetitions, "warmups": warmups,
              "timeout_seconds": args.timeout_seconds, "work_size_poll_seconds": 5,
              "scripts": scripts, "binary_identities": identities,
              "tool_environment": TOOL_ENVIRONMENT}
    plan = {
        "schema_version": 1, "status": "prepared_not_executed", "run_mode": args.run_mode,
        "claim_scope": "development_quality_mechanism_only" if args.run_mode == "mechanism" else "development_native_benchmark_only",
        "resource_superiority_claim_allowed": args.run_mode == "benchmark",
        "sota_established": False, "holdout_data_acquired": False, "root": str(root), "repo": str(repo),
        "candidate_tool": args.candidate_tool, "tools": tools,
        "source_manifest": source, "environment": environment, "binary_identities": identities,
        "tool_versions": versions,
        "inputs": inputs, "input_signature": canonical_sha(inputs), "configuration": config,
        "configuration_sha256": canonical_sha(config), "environment_signature": canonical_sha(environment),
        "candidate_configuration": candidate_configuration,
        "candidate_configuration_sha256": sota_evidence.candidate_configuration_sha256(candidate_configuration),
        "candidate_command": candidate_configuration,
        "scripts": scripts, "mintx_command_template": str(args.mintx_command_template.resolve()),
        "template_sha256": inner.sha256_file(args.mintx_command_template),
        "input_manifest_path": str(args.input_manifest.resolve()),
        "input_manifest_sha256": inner.sha256_file(args.input_manifest),
        "hash_validation_policy": "Prior verified SHA declarations during preparation; full contents reverified inside every container before timing.",
        "primary_memory_definition": inner.PRIMARY_MEMORY_DEFINITION,
        "cgroup_memory_definition": inner.CGROUP_DEFINITION,
        "jobs": schedule(tools, repetitions, warmups, args.seed),
        "quality": None,
    }
    if args.quality_inputs is not None:
        prior_quality = load_json(args.quality_inputs)
        quality = prior_quality["inputs"]
        if canonical_sha(quality) != prior_quality["evaluation_signature"]:
            raise ValueError("prior quality input signature differs from its manifest")
        if any(quality[name] for name in ["skip_remap", "skip_reference", "skip_chimera"]):
            raise ValueError("this profile requires all quality metrics")
        for name, item in zip(["left", "right"], inputs):
            if quality[name] != item:
                raise ValueError("quality manifest uses different paired reads: " + name)
        quality_files = []
        for name in ["reference_cdna", "reference_genome", "reference_gtf", "salmon_quant"]:
            item = quality.get(name)
            if not item:
                raise ValueError("complete quality input required: " + name)
            path = Path(item["path"]).resolve()
            if not inside(path, repo) or not path.is_file() or path.stat().st_size != item["size"]:
                raise ValueError("quality reference is missing, outside repo, or changed size: " + name)
            quality_files.append({"name": name, "path": str(path), "sha256": require_sha(item["sha256"]), "size": item["size"]})
        command = ["/opt/bench/bin/python", str(repo / "bench/evaluate_real_rnaseq_assemblies.py"),
                   "--root", str(root), "--left", str(left), "--right", str(right),
                   "--tools", ",".join(plan["tools"]), "--threads", "8",
                   "--minimap2", "/opt/bench/bin/minimap2", "--bowtie2", "/opt/bench/bin/bowtie2",
                   "--bowtie2-build", "/opt/bench/bin/bowtie2-build"]
        for item in quality_files:
            command.extend(["--" + item["name"].replace("_", "-"), item["path"]])
        executable_paths = ["/opt/bench/bin/python", "/opt/bench/bin/minimap2", "/opt/bench/bin/bowtie2",
                            "/opt/bench/bin/bowtie2-align-s", "/opt/bench/bin/bowtie2-build-s"]
        executable_files = [{"path": x["path"], "sha256": x["sha256"]} for path in executable_paths
                            for x in smoke["executables"] if x["path"] == path]
        if len(executable_files) != len(executable_paths):
            raise ValueError("quality executable identities incomplete")
        plan["quality"] = {"command": command, "files": quality_files,
                           "executable_files": executable_files,
                           "prior_manifest": str(args.quality_inputs.resolve()),
                           "prior_manifest_sha256": inner.sha256_file(args.quality_inputs),
                           "expected_evaluation_signature": prior_quality["evaluation_signature"] if all(
                               quality[name]["command"] == command for name, command in [
                                   ("minimap2", "/opt/bench/bin/minimap2"),
                                   ("bowtie2", "/opt/bench/bin/bowtie2"),
                                   ("bowtie2_build", "/opt/bench/bin/bowtie2-build")]) else None,
                           "status": "prepared_not_executed", "skipped_metrics": [],
                           "busco_status": "not_prepared; full comparison summarizer additionally requires verified BUSCO evidence"}
        config["quality"] = plan["quality"]
        plan["configuration_sha256"] = canonical_sha(config)
    inner.write_json(root / "plan.json", plan)
    (root / "plan.sha256").write_text(inner.sha256_file(root / "plan.json") + "\n")
    return root / "plan.json"


def docker_command(plan: dict[str, object], request: Path, name: str) -> list[str]:
    repo, root = plan["repo"], plan["root"]
    # Retain the stopped container until its actual exit/OOM state is captured;
    # launch() removes only this uniquely named container in its finally block.
    return ["docker", "run", "--name", name, "--platform", "linux/arm64",
            "--network", "none", "--read-only", "--cpus", "8", "--memory", "7g",
            "--memory-swap", "7g", "--cgroupns", "private", "--tmpfs", "/tmp:rw,nosuid,nodev,size=256m",
            "--mount", f"type=bind,src={repo},dst={repo},readonly",
            "--mount", f"type=bind,src={root},dst={root}", "--env", "LC_ALL=C", "--env", "LANG=C",
            "--entrypoint", "/opt/bench/bin/python", plan["environment"]["image_id"],
            str(Path(repo) / "bench/linux_rnaseq_benchmark_inner.py"),
            "--request", str(request), "--request-sha256", inner.sha256_file(request)]


def validate_plan(plan_path: Path) -> dict[str, object]:
    expected = (plan_path.parent / "plan.sha256").read_text().strip()
    if inner.sha256_file(plan_path) != require_sha(expected):
        raise ValueError("frozen plan content changed")
    plan = load_json(plan_path)
    if canonical_sha(plan["configuration"]) != plan["configuration_sha256"]:
        raise ValueError("configuration signature differs")
    for path, digest in plan["scripts"].items():
        if inner.sha256_file(Path(path)) != digest:
            raise ValueError("frozen bench script changed: " + path)
    if inner.sha256_file(Path(plan["mintx_command_template"])) != plan["template_sha256"]:
        raise ValueError("candidate template changed")
    image = json.loads(subprocess.check_output(["docker", "image", "inspect", plan["environment"]["image_id"]], text=True))[0]
    if image["Id"] != plan["environment"]["image_id"] or image["Architecture"] != "arm64" or image["Os"] != "linux":
        raise ValueError("fixed native image does not match")
    server = json.loads(subprocess.check_output(["docker", "info", "--format", "{{json .}}"], text=True))
    if server["Architecture"] != "aarch64" or server["OSType"] != "linux":
        raise ValueError("native server architecture mismatch; emulation is not allowed")
    for name in ["NCPU", "MemTotal", "ServerVersion", "KernelVersion", "CgroupVersion"]:
        if server[name] != plan["environment"]["docker_vm"][name]:
            raise ValueError("Docker VM environment changed: " + name)
    return plan


def job_spec(plan: dict[str, object], job: dict[str, object], work: Path) -> dict[str, object]:
    left, right = [Path(item["path"]) for item in plan["inputs"]]
    if job["tool"] == plan["candidate_tool"]:
        return candidate_spec(Path(plan["mintx_command_template"]), left, right, work)
    entries = external_specs(Path(plan["repo"]), left, right, work)
    entry = next(x for x in entries if x.name == job["tool"])
    return {"command": entry.command, "assembly_candidates": [str(p) for p in entry.assembly_candidates],
            "version_command": entry.version_command}


def make_request(plan: dict[str, object], job: dict[str, object], directory: Path,
                 *, quality: bool = False) -> dict[str, object]:
    work = directory / "work"
    if quality:
        spec = {"command": plan["quality"]["command"]}
        files = plan["inputs"] + plan["quality"]["files"] + plan["quality"]["executable_files"]
    else:
        spec = job_spec(plan, job, work)
        files = plan["inputs"] + plan["binary_identities"][job["tool"]]["files"]
        marker = "/DECLARED_WORK" + ("/" + plan["candidate_tool"] if job["tool"] == plan["candidate_tool"] else "")
        normalized = [str(arg).replace(str(work), marker) for arg in spec["command"]]
        if normalized != plan["configuration"]["commands"][job["tool"]]:
            raise ValueError("generated tool command differs from frozen contract")
    files = files + [{"path": path, "sha256": digest} for path, digest in plan["scripts"].items()]
    return {
        "schema_version": 1, "command": spec["command"], "working_directory": str(work),
        "result_directory": str(directory), "temporary_directory": str(work / "tmp"),
        "home_directory": str(work / "tmp/home"), "verified_files": files,
        "image_id": plan["environment"]["image_id"], "image_source_manifest": "/opt/mintx-source-manifest.json",
        "source_tree_sha256": plan["source_manifest"]["source_tree_sha256"],
        "configuration_sha256": plan["configuration_sha256"], "cpu_cap": CPU_CAP,
        "memory_limit_bytes": MEMORY_LIMIT_BYTES, "cache_policy": CACHE_POLICY,
        "inner_script_sha256": plan["scripts"][str(Path(plan["repo"]) / "bench/linux_rnaseq_benchmark_inner.py")],
        "tool_environment": {} if quality else plan["configuration"]["tool_environment"].get(job["tool"], {}),
        "timeout_seconds": plan["configuration"]["timeout_seconds"], "work_size_poll_seconds": 5,
    }


def append_journal(root: Path, record: object) -> None:
    with (root / "journal.jsonl").open("a") as handle:
        handle.write(json.dumps(record, sort_keys=True) + "\n")


def completed_quality_signature(plan: dict[str, object]) -> str:
    metrics = Path(plan["root"]) / "metrics"
    manifest = load_json(metrics / "evaluation_inputs.json")
    signature = manifest["evaluation_signature"]
    if canonical_sha(manifest["inputs"]) != signature:
        raise ValueError("quality evaluation signature differs from its manifest")
    expected = plan["quality"]["expected_evaluation_signature"]
    if expected is not None and signature != expected:
        raise ValueError("quality evaluator does not match the declared native input signature")
    with (metrics / "assembly_quality.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if (len(rows) != len(plan["tools"]) or {row["tool"] for row in rows} != set(plan["tools"])
            or any(row["evaluation_signature"] != signature for row in rows)):
        raise ValueError("quality output does not contain all and only the declared tools/signature")
    return signature


def launch(plan: dict[str, object], job: dict[str, object], directory: Path,
           *, quality: bool = False, run_command=None) -> dict[str, object]:
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "work").mkdir()
    if not quality and job["tool"] in EXTERNAL_TOOLS:
        # The original entrypoint creates this parent before build_specs' tool
        # output directory. Keep that contract for wrappers using plain mkdir.
        (directory / "work" / job["tool"]).mkdir()
    request = make_request(plan, job, directory, quality=quality)
    inner.write_json(directory / "request.json", request)
    name = "mintx-linux-" + Path(plan["root"]).name[-12:] + "-" + ("quality" if quality else job["tool"] + "-" + job["phase"] + "-" + str(job["replicate"]))
    command = docker_command(plan, directory / "request.json", name)
    record = {"schema_version": 1, **job, "status": "running", "directory": str(directory),
              "docker_command": command, "command": request["command"],
              "source_tree_sha256": request["source_tree_sha256"], "image_id": request["image_id"],
              "configuration_sha256": request["configuration_sha256"],
              "input_signature": plan["input_signature"], "environment_signature": plan["environment_signature"],
              "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC,
              "resource_observation_complete": False}
    inner.write_json(directory / "run.json", record)
    append_journal(Path(plan["root"]), record)
    start = time.monotonic()
    try:
        with (directory / "docker.stdout.log").open("w") as stdout, (directory / "docker.stderr.log").open("w") as stderr:
            result = (run_command or subprocess.run)(command, stdout=stdout, stderr=stderr)
        record["docker_returncode"] = result.returncode
        for filename in ["cgroup-before.json", "cgroup-final.json"]:
            if (directory / filename).is_file():
                record[filename.removesuffix(".json").replace("-", "_")] = load_json(directory / filename)
        if run_command is None:
            record["docker_state"] = json.loads(subprocess.check_output(
                ["docker", "inspect", "--format", "{{json .State}}", name], text=True))
            if record["docker_state"]["Running"] or record["docker_state"]["OOMKilled"]:
                raise ValueError("container is still running or was killed by OOM")
            if record["docker_state"]["ExitCode"] != result.returncode:
                raise ValueError("container exit differs from Docker client exit")
        observed = load_json(directory / "inner-result.json")
        for key in ["image_id", "source_tree_sha256", "configuration_sha256"]:
            if observed[key] != request[key]:
                raise ValueError("inner provenance mismatch: " + key)
        record["inner"] = observed
        record["resource_observation_complete"] = all(
            key in observed for key in ["cgroup_before", "cgroup_after", "cgroup_event_delta",
                                        "seconds", "peak_rss_bytes", "gnu_time_exit_status"])
        record["status"] = "ok" if result.returncode == 0 and observed["status"] == "ok" else "failed"
        if record["status"] == "ok":
            inner.validate_limits(observed["cgroup_after"], request)
            if (observed["primary_memory_metric"] != inner.PRIMARY_MEMORY_METRIC
                    or observed["returncode"] != 0 or observed["gnu_time_exit_status"] != 0
                    or observed["terminated_by_signal"] is not None or observed["timed_out"]
                    or observed["seconds"] <= 0 or observed["peak_rss_bytes"] <= 0
                    or observed["cgroup_event_delta"].get("oom", 0)
                    or observed["cgroup_event_delta"].get("oom_kill", 0)):
                raise ValueError("inner successful status contradicts measured resource fields")
        if record["status"] == "ok" and quality:
            record["evaluation_signature"] = completed_quality_signature(plan)
            record["evaluation_inputs"] = str(Path(plan["root"]) / "metrics" / "evaluation_inputs.json")
        if record["status"] == "ok" and not quality:
            spec = job_spec(plan, job, directory / "work")
            assembly = next((Path(path) for path in spec["assembly_candidates"] if Path(path).is_file() and Path(path).stat().st_size), None)
            if assembly is None or not inside(assembly, directory / "work"):
                raise ValueError("completed tool did not produce a nonempty owned assembly")
            with assembly.open() as handle:
                first = next((line.strip() for line in handle if line.strip()), "")
            if not first.startswith(">"):
                raise ValueError("assembly is not FASTA")
            artifacts = directory / "artifacts"
            artifacts.mkdir()
            retained = artifacts / "assembly.fa"
            shutil.copyfile(assembly, retained)
            record.update(assembly=str(retained), assembly_sha256=inner.sha256_file(retained),
                          binary_sha256=plan["binary_identities"][job["tool"]]["binary_sha256"])
            for path in (directory / "work").glob("*"):
                if path.is_file() and path.suffix in {".tsv", ".gfa", ".fa"} and path != assembly:
                    shutil.copyfile(path, artifacts / path.name)
        if record["status"] == "ok":
            record["seconds"] = observed["seconds"]
            record["peak_rss_bytes"] = observed["peak_rss_bytes"]
            record["peak_cgroup_memory_bytes"] = observed["peak_cgroup_memory_bytes"]
            record["peak_work_bytes"] = observed["peak_work_bytes"]
    except KeyboardInterrupt:
        record.update(status="failed", error="Interrupted; owned container removed before leaving benchmark slot")
    except Exception as exc:
        record.update(status="failed", error=f"{type(exc).__name__}: {exc}")
    finally:
        if run_command is None:
            try:
                removed = subprocess.run(["docker", "rm", "-f", name],
                                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                record["owned_container_removed"] = removed.returncode == 0
                if removed.returncode != 0 and record["status"] == "ok":
                    record.update(status="failed", cleanup_error="owned container removal failed")
            except OSError as exc:
                record.update(status="failed", owned_container_removed=False,
                              cleanup_error=f"{type(exc).__name__}: {exc}")
        record["host_docker_elapsed_seconds_diagnostic"] = time.monotonic() - start
        record["host_docker_rss_used"] = False
        inner.write_json(directory / "run.json", record)
        append_journal(Path(plan["root"]), record)
    return record


def write_tsv(path: Path, rows: list[dict[str, object]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def publish_resources(plan: dict[str, object], records: list[dict[str, object]]) -> dict[str, object]:
    measured = [r for r in records if r["phase"] == "measured"]
    rows = []
    for record in measured:
        rows.append({"tool": record["tool"], "replicate": record["replicate"], "status": record["status"],
                     "seconds": record.get("seconds", ""), "peak_rss_bytes": record.get("peak_rss_bytes", ""),
                     "peak_ram_gib": record["peak_rss_bytes"] / 2**30 if record.get("peak_rss_bytes") else "",
                     "peak_cgroup_memory_bytes": record.get("peak_cgroup_memory_bytes", ""),
                     "peak_work_bytes": record.get("peak_work_bytes", ""), "threads": CPU_CAP,
                     "environment_signature": plan["environment_signature"], "input_signature": plan["input_signature"],
                     "binary_sha256": record.get("binary_sha256", plan["binary_identities"][record["tool"]]["binary_sha256"]),
                     "configuration_sha256": plan["configuration_sha256"], "command": shlex.join(record["command"]),
                     "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC, "run_record": str(Path(record["directory"]) / "run.json")})
    fields = ["tool", "replicate", "status", "seconds", "peak_ram_gib", "peak_rss_bytes", "peak_cgroup_memory_bytes",
              "peak_work_bytes", "threads", "environment_signature", "input_signature", "binary_sha256",
              "configuration_sha256", "command", "primary_memory_metric", "run_record"]
    root = Path(plan["root"])
    write_tsv(root / "metrics/resource_runs.tsv", rows, fields)
    summary, divergence = [], []
    for tool in plan["tools"]:
        tool_runs = [r for r in measured if r["tool"] == tool]
        completed = [r for r in tool_runs if r["status"] == "ok"]
        hashes = {r["assembly_sha256"] for r in completed}
        if len(hashes) > 1:
            divergence.append(tool)
        passed = len(completed) == plan["configuration"]["repetitions"] and len(hashes) == 1
        row = {"tool": tool, "status": "ok" if passed else "failed", "returncode": "0" if passed else "1",
               "seconds": statistics.median(r["seconds"] for r in completed) if passed else "",
               "peak_rss_bytes": int(statistics.median(r["peak_rss_bytes"] for r in completed)) if passed else "",
               "peak_cgroup_memory_bytes": int(statistics.median(r["peak_cgroup_memory_bytes"] for r in completed)) if passed else "",
               "peak_work_bytes": int(statistics.median(r["peak_work_bytes"] for r in completed)) if passed else "",
               "assembly": str(root / "assemblies" / (tool + ".fa")) if passed else "", "version": plan["tool_versions"][tool],
               "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC, "completed_repetitions": len(completed)}
        if passed:
            shutil.copyfile(completed[0]["assembly"], root / "assemblies" / (tool + ".fa"))
        summary.append(row)
    write_tsv(root / "metrics/assembler_resources.tsv", summary,
              ["tool", "status", "returncode", "seconds", "peak_rss_bytes", "peak_cgroup_memory_bytes", "peak_work_bytes", "assembly", "version", "primary_memory_metric", "completed_repetitions"])
    result = {"status": "ok" if all(r["status"] == "ok" for r in summary) else "incomplete_or_failed",
              "assembly_divergence_tools": divergence, "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC,
              "primary_memory_definition": inner.PRIMARY_MEMORY_DEFINITION, "cgroup_memory_definition": inner.CGROUP_DEFINITION,
              "medians_use_completed_repeats_only_when_all_declared_repeats_complete_and_assembly_hashes_identical": True}
    inner.write_json(root / "metrics/resource_summary.json", result)
    return result


def publish_mechanism(plan: dict[str, object], records: list[dict[str, object]]) -> dict[str, object]:
    root = Path(plan["root"])
    passed = (len(records) == 1 and records[0]["status"] == "ok"
              and records[0]["phase"] == "warmup" and records[0]["replicate"] == 1)
    rows = []
    for record in records:
        rows.append({"tool": record["tool"], "status": record["status"], "phase": record["phase"],
                     "seconds": record.get("seconds", ""), "peak_rss_bytes": record.get("peak_rss_bytes", ""),
                     "peak_cgroup_memory_bytes": record.get("peak_cgroup_memory_bytes", ""),
                     "primary_memory_metric": inner.PRIMARY_MEMORY_METRIC,
                     "resource_superiority_claim_allowed": False,
                     "run_record": str(Path(record["directory"]) / "run.json")})
    if passed:
        shutil.copyfile(records[0]["assembly"], root / "assemblies" / (records[0]["tool"] + ".fa"))
    write_tsv(root / "metrics/mechanism_observation.tsv", rows,
              ["tool", "status", "phase", "seconds", "peak_rss_bytes", "peak_cgroup_memory_bytes",
               "primary_memory_metric", "resource_superiority_claim_allowed", "run_record"])
    result = {"status": "ok" if passed else "failed", "claim_scope": "development_quality_mechanism_only",
              "resource_superiority_claim_allowed": False, "comparable_resource_repetitions": 0,
              "resource_medians_published": False, "sota_established": False}
    inner.write_json(root / "metrics/mechanism_summary.json", result)
    return result


def execute(args: argparse.Namespace) -> int:
    plan = validate_plan(args.plan.resolve())
    root = Path(plan["root"])
    mechanism = plan["run_mode"] == "mechanism"
    if mechanism != args.mechanism_only:
        raise ValueError("execution mode must match the frozen plan's mechanism/benchmark scope")
    if not mechanism and not args.exclusive_cpu_slot:
        raise ValueError("execute requires --exclusive-cpu-slot; these resource runs need root's quiet benchmark slot")
    if args.evaluate and plan["quality"] is None:
        raise ValueError("quality evaluation inputs were not declared in the frozen plan")
    if (root / "execution.json").exists():
        raise ValueError("execution already attempted; prepare a fresh plan instead of reusing checkpoints")
    execution = {"started_at": datetime.now(timezone.utc).isoformat(), "status": "running",
                 "run_mode": plan["run_mode"], "claim_scope": plan["claim_scope"],
                 "resource_superiority_claim_allowed": not mechanism,
                 "exclusive_cpu_slot_asserted": args.exclusive_cpu_slot,
                 "records": [], "sota_established": False}
    inner.write_json(root / "execution.json", execution)
    for job in plan["jobs"]:
        directory = root / "runs" / job["tool"] / (job["phase"] + "-" + str(job["replicate"]))
        print(f"[{job['tool']}] {job['phase']} {job['replicate']} starting", flush=True)
        record = launch(plan, job, directory)
        execution["records"].append(record)
        inner.write_json(root / "execution.json", execution)
        print(f"[{job['tool']}] {record['status']}", flush=True)
        if record["status"] != "ok":
            execution["status"] = "failed"
            break
        if not args.keep_work:
            shutil.rmtree(directory / "work")
    summary = (publish_mechanism if mechanism else publish_resources)(plan, execution["records"])
    if execution["status"] != "failed":
        execution["status"] = "complete" if summary["status"] == "ok" else "failed"
    if args.evaluate and execution["status"] == "complete":
        record = launch(plan, {"tool": "quality", "phase": "quality", "replicate": 1}, root / "quality/run", quality=True)
        execution["quality"] = record
        if record["status"] != "ok":
            execution["status"] = "failed"
    execution["completed_at"] = datetime.now(timezone.utc).isoformat()
    inner.write_json(root / "execution.json", execution)
    return 0 if execution["status"] == "complete" else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    pre = sub.add_parser("prepare", help="declare commands/provenance only; no assembler starts")
    pre.add_argument("--repo", type=Path, default=Path(__file__).resolve().parents[1])
    pre.add_argument("--output-parent", type=Path, required=True)
    pre.add_argument("--environment-dir", type=Path, required=True)
    pre.add_argument("--input-manifest", type=Path, required=True)
    pre.add_argument("--mintx-command-template", type=Path, required=True)
    pre.add_argument("--left", type=Path, required=True)
    pre.add_argument("--right", type=Path, required=True)
    pre.add_argument("--candidate-tool", default="mintx-v2-native-v3")
    pre.add_argument("--run-mode", choices=["benchmark", "mechanism"], default="benchmark")
    pre.add_argument("--tools", default="", help="mechanism mode requires one named external tool")
    pre.add_argument("--repetitions", type=int)
    pre.add_argument("--warmups", type=int)
    pre.add_argument("--seed", type=int, default=20261002)
    pre.add_argument("--timeout-seconds", type=float, default=21600)
    pre.add_argument("--quality-inputs", type=Path)
    run = sub.add_parser("execute", help="run only in root's exclusive CPU slot")
    run.add_argument("--plan", required=True, type=Path)
    run.add_argument("--exclusive-cpu-slot", action="store_true")
    run.add_argument("--mechanism-only", action="store_true",
                     help="execute only a declared single-tool warmup, without resource medians")
    run.add_argument("--evaluate", action="store_true")
    run.add_argument("--keep-work", action="store_true")
    args = parser.parse_args(argv)
    def stop_on_term(signum, frame):
        raise KeyboardInterrupt
    old_term_handler = signal.getsignal(signal.SIGTERM)
    if args.action == "execute":
        signal.signal(signal.SIGTERM, stop_on_term)
    try:
        if args.action == "prepare":
            print(prepare(args))
            return 0
        return execute(args)
    except (ValueError, OSError, KeyError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    finally:
        if args.action == "execute":
            signal.signal(signal.SIGTERM, old_term_handler)


if __name__ == "__main__":
    raise SystemExit(main())
