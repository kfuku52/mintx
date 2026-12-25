"""Recreate the audited Phase 1 project in a private root for one test."""
import csv
import io
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile
from unittest.mock import patch

import phase1
import phase1_plan as plan


def use_frozen_project(case):
    repo = plan.ROOT
    root = Path(case.enterContext(tempfile.TemporaryDirectory())).resolve()
    source = subprocess.check_output(
        ["git", "archive", plan.COMMIT, "--", "Cargo.lock", "Cargo.toml", "crates", "src", "tests"],
        cwd=repo)
    with tarfile.open(fileobj=io.BytesIO(source)) as archive:
        archive.extractall(root, filter="data")

    lock = plan.LOCK.relative_to(repo)
    node = phase1.NODE.relative_to(repo)
    remote = phase1.REMOTE.relative_to(repo)
    for path in (lock, plan.LOW, plan.REFERENCES, plan.CANDIDATES, *plan.MODULES,
                 node, remote, "bench/phase1.py", "bench/phase1_plan.py", "bench/phase1_pack.py",
                 "bench/phase1_worker.py", "bench/phase1_build.sh"):
        (root/path).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(repo/path, root/path)

    # The untracked panel's row and field order are part of its locked digest.
    samples = json.loads((root/lock).read_bytes())["samples"]
    with (root/plan.CANDIDATES).open() as stream:
        candidates_by_run = {r["run_accession"]: r for r in csv.DictReader(stream, delimiter="\t")}
    panel = root/plan.PANEL
    panel.parent.mkdir(parents=True)
    panel.write_bytes(plan.encode([
        dict(accession=r["accession"], run=r["run"], domain=r["organism"],
             **candidates_by_run[r["run"]]) for r in samples
    ]))

    case.enterContext(patch.multiple(plan, ROOT=root, LOCK=root/lock))
    case.enterContext(patch.multiple(phase1, ROOT=root, NODE=root/node, REMOTE=root/remote))
    return root
