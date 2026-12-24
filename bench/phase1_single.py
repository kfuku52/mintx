"""Continue the pinned live campaign. No init, build, QC or repeated submissions."""
import argparse
import json
import os
from pathlib import Path
import plistlib
import re
import subprocess
import sys
import tempfile
import time

import phase1 as base
import phase1_plan as plan
import phase1_single_hgc as hgc
from phase1_plan import require

LABEL = "org.mintx." + hgc.RUN
# Reopened receipts for proof, build, all QC and the three complete rice blocks
# at reservation time. RNA-Bloom was still running under its pinned job ID.
HISTORY = "cd27db2f8f2bd8f20fcab0cfd9bf8e208149bb8a5153d2af8d24ad5a3ca65fee"


def scheduler(relay):
    # Send the existing store as an in-memory import. No installation or change
    # to the package, the node script, the worker or the original controller.
    remote = base.Relay(relay.storage, relay.run, relay.package)
    remote.remote = ("import sys, types\n"
                     "store = types.ModuleType('phase1_store')\n"
                     "sys.modules[store.__name__] = store\n"
                     f"exec({relay.remote!r}, vars(store))\n" +
                     Path(hgc.__file__).read_text())
    return remote


def status(remote, batches):
    state = remote.call("hgc", "status")
    owner = state["owner"]
    require(hgc.digest(owner) == hgc.OWNER and owner["batches"] == batches and
            owner["lock"] == remote.lock == hgc.PACKAGE and
            owner["script"] == plan.digest(remote.script) == hgc.SCRIPT, "wrong frozen owner")
    require(list(state["jobs"]) == batches[:len(state["jobs"])] and
            len(state["jobs"]) >= hgc.CUTOFF, "wrong submission prefix")
    return state


def validate(item, index, unit, frozen, rows, inputs):
    report, env = item["report"], item["environment"]
    require(env["queue"] == frozen["queue"] and env["slots"] == frozen["slots"], "allocation")
    condition = report["status"]
    require(condition == "ok" or (index >= 18 and condition in ("failed", "timeout")),
            f"{unit} stopped with {condition}")
    if unit == "probe":
        require(report["probe"] == hgc.PACKAGE, "probe changed")
        return
    if unit == "build":
        require(report["mintx"] == hgc.BINARY, "binary changed")
        return
    run = unit[3:] if index < 18 else unit.split("-", 1)[0]
    row = rows[run]
    require(all(report[k] == row[k] for k in ("run", "group", "accession", "index_sha256",
                                              "reference_comparison")) and
            report["image"] == frozen["image_sha256"] and
            report["versions"]["mintx-v3"] == [hgc.BINARY, "mintx 0.3.11"], "input provenance")
    qc = report["qc"]
    require(qc["status"] == "ok" and qc["run"] == run and qc["raw"] == row["raw"] and
            qc["seed"] == frozen["seed"] and qc["shortfall"] == 0 and
            qc["passing"] == qc["total"] == row["prior_qc"]["pairs"] >= frozen["target"] and
            qc["samples"][str(plan.SMALL)] == row["prior_qc"]["samples"][str(plan.SMALL)] and
            report["expression"]["eligible"] > 0, "ineligible input")
    if index < 18:
        inputs[run] = base.fingerprint(report)
        if index == 17:
            require(hgc.digest(inputs) == hgc.INPUTS, "QC fingerprints changed")
        return
    batch, suffix = unit.split(".")
    trial = int(suffix)
    tool = batch.split("-", 1)[1]
    metrics = report["metrics"]
    expected = frozen["external"].get(tool, dict(sha256=hgc.BINARY, version="mintx 0.3.11"))
    require(plan.digest(env["cpu"].encode()) == hgc.CPU and
            base.fingerprint(report) == inputs[run], "CPU or QC changed")
    require(report["trial"] == trial and report["warmup"] is (trial == 0) and
            metrics["status"] == condition and metrics["tool"] == tool and
            metrics["tool_sha256"] == expected["sha256"] and metrics["version"] == expected["version"]
            and metrics["runner_sha256"] == frozen["hashes"][plan.RUNNER] and
            [metrics[k+"_sha256"] for k in ("left", "right")] ==
            qc["samples"][str(frozen["target"])]["sha256"], "wrong trial or assembler")
    if trial and condition == "ok":
        quality = report["quality"]
        chimera = "chimera_candidate_sequences" if row["organism"] == "eukaryote" else "chimera_candidates"
        require(quality["records"] > 0 and "partial" in quality and chimera in quality and
                "properly_paired" in quality and metrics["assembly_sha256"], "missing scores")
    # Never replace a failed first measurement with a later success.
    if trial == (1 if index < hgc.CUTOFF else 3):
        costs = {k: metrics[k] for k in ("seconds", "cpu_seconds", "peak_rss_bytes",
                                         "sampled_group_rss_bytes", "peak_work_bytes")}
        print(json.dumps(dict(selected=unit, job=item["receipt"]["meta"]["identity"]["job"],
                              group=row["group"], reference_comparison=row["reference_comparison"],
                              status=condition, costs=costs, assembly_sha256=metrics["assembly_sha256"],
                              quality=report.get("quality"))), flush=True)


def handoff(relay, unit, job, live):
    polls = 0
    while True:
        state = relay.call("hgc", "poll", unit)
        require(state.get("job") == job, f"missing or changed job for {unit}")
        if state["state"] == "archived":
            item = relay.call("storage", "verify", unit, state["meta"])
            break
        if state["state"] == "ready":
            if not live:
                return None
            item = relay.archive(unit, state)
            state = relay.call("hgc", "poll", unit)
            break
        require(state["state"] == "waiting" and state["exit"] is None,
                f"{job} stopped before {unit} handoff")
        if polls % 20 == 0:
            relay.call("hgc", "alive", unit)
            print("waiting", unit, job, flush=True)
        if not live:
            return None
        polls += 1
        time.sleep(15)
    require(state["state"] == "archived" and state["job"] == job and not state["pending"] and
            state["ack"] == item["receipt"] and state["meta"] == item["receipt"]["meta"] and
            state["meta"]["identity"] == dict(run=hgc.RUN, lock=hgc.PACKAGE, job=job, unit=unit),
            "handoff records differ")
    return item


def finished(relay, unit, job, live):
    for _ in range(20):
        record = relay.call("hgc", "poll", unit)
        require(record["state"] == "archived" and record["job"] == job, "lost terminal handoff")
        if record["exit"] is not None:
            require(record["exit"] == "0", f"job {job} exit {record['exit']}")
            return True
        if not live:
            return False
        time.sleep(15)
    raise ValueError(f"job {job} missing exit")


def submit(remote, relay, batches, batch, receipts, inputs):
    for _ in range(20):
        state = status(remote, batches)
        require(list(state["jobs"]) == batches[:batches.index(batch)], "another submission")
        if not state["active"]:
            break
        time.sleep(15)
    else:
        raise ValueError("scheduler has not retired the last job")
    require(relay.call("storage", "health")["mount"] == state["owner"]["mount"], "wrong QNAP")
    guard()
    return remote.call("hgc", "submit", batch+".3",
                       dict(inputs=inputs, proof=hgc.digest(receipts)), relay.script)


def campaign(relay, remote, frozen, live=False):
    batches = list(plan.jobs(frozen))
    rows = {row["run"]: row for row in frozen["samples"]}
    jobs = status(remote, batches)["jobs"]
    receipts, inputs = [], {}
    for i, batch in enumerate(batches):
        if i == hgc.CUTOFF-1:
            require(hgc.digest(receipts) == HISTORY, "changed pre-cutover receipts")
        job = jobs.get(batch)
        if not job:
            require(i >= hgc.CUTOFF, "missing prior job")
            if not live:
                print("next", batch+".3")
                break
            job = submit(remote, relay, batches, batch, receipts, inputs)
            print("submitted", batch+".3", job, flush=True)
        for unit in hgc.units(i, batch):
            item = handoff(relay, unit, job, live)
            if item is None:
                print("pending", unit, job, "verified", len(receipts), hgc.digest(receipts))
                return
            validate(item, i, unit, frozen, rows, inputs)
            receipts.append(item["receipt"])
        if not finished(relay, unit, job, live):
            print("awaiting exit", job)
            return
        print("verified", batch, job, "exit 0", len(receipts), hgc.digest(receipts), flush=True)
    print("verified handoffs", len(receipts), hgc.digest(receipts), flush=True)


def guard():
    # Reuse the original launchd label as a per-campaign mutex. A second
    # bootstrap (including the old launcher) cannot displace this process.
    info = subprocess.check_output(["/bin/launchctl", "list", LABEL], text=True)
    require(os.getppid() == 1 and re.search(r'"PID" = ' + str(os.getpid()) + ';', info),
            "relay must own the campaign launchd service")


def launch():
    service = subprocess.run(["/bin/launchctl", "list", LABEL], capture_output=True)
    require(service.returncode == 113, "campaign service still registered or unavailable")
    directory = Path(tempfile.mkdtemp(prefix="mintx-single.", dir="/private/tmp"))
    job = dict(Label=LABEL, RunAtLoad=True, KeepAlive=False, LaunchOnlyOnce=True,
               ProgramArguments=[sys.executable, "-BSu", str(Path(__file__).resolve()), "serve"],
               StandardOutPath=str(directory/"relay.log"), StandardErrorPath=str(directory/"relay.err"))
    path = directory/"job.plist"
    with path.open("xb") as out:
        plistlib.dump(job, out)
    print(LABEL, directory, flush=True)
    subprocess.run(["/bin/launchctl", "bootstrap", f"gui/{os.getuid()}", str(path)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["status", "check", "launch", "serve"])
    action = parser.parse_args().action
    os.umask(0o077)
    frozen = plan.audit()
    relay = base.Relay(base.STORAGE, hgc.RUN, base.bundle(frozen))
    require(relay.lock == hgc.PACKAGE and plan.digest(relay.script) == hgc.SCRIPT,
            "wrong package or interpreter")
    remote = scheduler(relay)
    if action in ("status", "launch"):
        state = status(remote, list(plan.jobs(frozen)))
        del state["owner"]
        print(json.dumps(state), flush=True)
        if action == "launch":
            launch()
    else:
        if action == "serve":
            guard()
        campaign(relay, remote, frozen, action == "serve")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as exc:
        sys.exit("stopped: " + str(exc))
