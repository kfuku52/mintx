#!/usr/bin/env python3
"""Serial Mintx campaign controller. Start and resume from the supplied copy only."""
import argparse
import gzip
import io
import json
import re
import secrets
import shlex
import subprocess as sp
import statistics
import sys
import tarfile
import time

from phase1_plan import (MODULES, REFERENCES, ROOT, TARGET, TOOLS, audit, digest, encode,
                         jobs, require, source_files)
from phase1_worker import fingerprint

HGC = "benchmark-compute"
STORAGE = "benchmark-storage"
NODE = ROOT/"bench/phase1_node.sh"
REMOTE = ROOT/"bench/phase1_store.py"
SSH = ["ssh", "-T", "-oBatchMode=yes", "-oStrictHostKeyChecking=yes", "-oUpdateHostKeys=no",
       "-oConnectTimeout=15", "-oServerAliveInterval=30", "-oServerAliveCountMax=3",
       "-oClearAllForwardings=yes", "-oForwardAgent=no", "-oControlMaster=no", "-oControlPath=none"]
# Even "health" creates a new probe. Only these requests are safe to replay.
READS = {("hgc", a) for a in ("status", "poll", "alive", "preflight")} | {("storage", "verify")}
READ_BACKOFF = (5, 15, 45, 90)


def bundle(plan):
    paths = [*source_files(), *MODULES, REFERENCES, *(f"bench/phase1{suffix}" for suffix in
             (".py", "_plan.py", "_store.py", "_pack.py", "_worker.py", "_node.sh", "_build.sh"))]
    content = {p: (ROOT/p).read_bytes() for p in paths}
    content["plan.json"] = encode(plan)
    content["files.sha"] = "".join(f"{digest(b)}  {name}\n" for name, b in content.items()).encode()
    buffer = io.BytesIO()
    with tarfile.open(mode="w", fileobj=buffer) as tar:
        for name, data in content.items():
            item = tarfile.TarInfo(name)
            item.size = len(data)
            tar.addfile(item, io.BytesIO(data))
    return gzip.compress(buffer.getvalue(), mtime=0)


def units(batch):
    if batch in ("build", "probe") or batch.startswith("qc-"):
        return [batch]
    return [batch + "." + str(i) for i in range(4)]


class Relay:
    def __init__(self, storage, run, package):
        require(re.fullmatch("mintx-phase1-[a-f0-9]{24}", run), "invalid campaign")
        require(storage is None or (re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]*", storage)
                                    and storage != HGC), "supply the authorized storage alias")
        self.storage = storage
        self.run = run
        self.package = package
        self.lock = digest(package)
        self.script = NODE.read_bytes()
        self.remote = REMOTE.read_text()

    def command(self, where, action, unit, data):
        storage = where == "storage"
        host = self.storage if storage else HGC
        require(host, "missing storage alias")
        python = "python3" if storage else '"$HOME/miniforge3/bin/python3"'
        args = ["-BS", "-c", self.remote, action, self.run, self.lock, unit, json.dumps(data)]
        return [*SSH, host, python + " " + shlex.join(args)]

    def call(self, where, action, unit="probe", data=None, payload=b""):
        cmd = self.command(where, action, unit, data)
        delays = READ_BACKOFF if (where, action) in READS and not payload else ()
        for delay in (*delays, None):
            try:
                proc = sp.run(cmd, input=payload, stdout=sp.PIPE, timeout=180)
            except sp.TimeoutExpired:
                reason = "timeout"
            else:
                if proc.returncode == 0:
                    return json.loads(proc.stdout)
                reason = f"exit {proc.returncode}"
                if proc.returncode != 255:
                    break
            if delay is None:
                break
            print(f"{where} {action} {unit} {reason}, retrying read in {delay}s", flush=True)
            time.sleep(delay)
        raise ValueError(f"{where} {action} {unit} failed, {reason}. Reconcile before resuming.")

    def install(self, batches):
        mount = self.call("storage", "init")["mount"]
        owner = dict(lock=self.lock, mount=mount, script=digest(self.script), batches=batches)
        result = self.call("hgc", "install", data=owner, payload=self.package)
        require(result["owner"] == owner, "staging identity mismatch")

    def transfer(self, unit, meta):
        # No local spool. Check both SSH statuses, including a late sender failure.
        with sp.Popen(self.command("hgc", "stream", unit, meta), stdout=sp.PIPE) as src:
            try:
                dest = sp.run(self.command("storage", "receive", unit, meta),
                              stdin=src.stdout, stdout=sp.PIPE, timeout=1800)
            finally:
                src.stdout.close()
            require(src.wait() == 0 and dest.returncode == 0, "transfer failed, stage retained")
            require(json.loads(dest.stdout)["receipt"]["meta"] == meta, "receipt mismatch")

    def archive(self, unit, state):
        meta = state["meta"]
        if state["pending"]:
            self.transfer(unit, meta)
        # Repeat from disk in a separate connection, also after a lost ACK.
        verified = self.call("storage", "verify", unit, meta)
        receipt = verified["receipt"]
        require(receipt["meta"] == meta, "destination receipt mismatch")
        result = self.call("hgc", "release", unit, receipt)
        require(result == dict(clean=True, sha256=meta["sha256"]), "cleanup not proven")
        print(unit, "verified", receipt["file"], "clean", meta["status"], flush=True)
        return verified

    def verify(self, unit):
        """Reopen one accepted archive and compare both endpoint records without mutation."""
        state = self.call("hgc", "poll", unit)
        require(state["state"] == "archived" and not state["pending"], "cleanup not confirmed")
        item = self.call("storage", "verify", unit, state["meta"])
        require(item["receipt"] == state["ack"] and item["receipt"]["meta"] == state["meta"],
                "archive and cleanup records differ")
        report = item["report"]
        summary = {k: report[k] for k in ("status", "mintx", "run", "returncode") if k in report}
        if "qc" in report:
            summary.update({k: report["qc"][k] for k in ("total", "passing", "shortfall")})
        return dict(unit=unit, job=state["job"], exit=state["exit"], clean=True,
                    file=item["receipt"]["file"], sha256=state["meta"]["sha256"], **summary)

    def execute(self, batch, arguments, mount):
        for unit in units(batch):
            polls = 0
            while True:
                state = self.call("hgc", "poll", unit)
                if state["state"] == "absent":
                    require(self.call("storage", "health")["mount"] == mount, "different archive")
                    job = self.call("hgc", "submit", unit, arguments, self.script)
                    print("submitted", batch, job, flush=True)
                elif state["state"] in ("ready", "archived"):
                    yield self.archive(unit, state)
                    break
                else:
                    require(state["state"] == "waiting" and state["exit"] is None,
                            f"{unit} stopped before handoff, job {state.get('job')}")
                    polls += 1
                    if polls % 20 == 0:
                        self.call("hgc", "alive", unit)
                time.sleep(15)
        for _ in range(20):
            state = self.call("hgc", "poll", unit)
            if state["exit"] is not None:
                require(state["exit"] == "0", f"{batch} scheduler script failed")
                return
            time.sleep(15)
        raise ValueError(f"{batch} missing final job status")


def summarize(reports):
    """No imputation or pooling across runs. Keep all status codes and varying outputs."""
    require([r["trial"] for r in reports] == list(range(4)) and
            [r["warmup"] for r in reports] == [True, False, False, False], "incomplete block")
    measured = [r for r in reports[1:] if r["status"] == "ok"]
    interrupted = len({r["job"] for r in reports}) != 1
    costs = {}
    for k in ("seconds", "cpu_seconds", "peak_rss_bytes", "sampled_group_rss_bytes", "peak_work_bytes"):
        values = [float(r["metrics"][k]) for r in measured if r["metrics"].get(k)]
        if values and not interrupted:
            costs[k] = dict(n=len(values), median=statistics.median(values), low=min(values), high=max(values))
    return dict(group=reports[0]["group"], reference_comparison=reports[0]["reference_comparison"],
                jobs=[r["job"] for r in reports], interrupted=interrupted,
                statuses=[r["status"] for r in reports], completed=len(measured), costs=costs,
                quality=[dict(trial=r["trial"], sha256=r["metrics"]["assembly_sha256"],
                              scores=r["quality"]) for r in measured])


def initialize(relay, plan):
    relay.call("hgc", "preflight", data=plan)
    relay.install(list(jobs(plan)))


def campaign(relay, plan, start):
    batches = list(jobs(plan))
    if start:
        initialize(relay, plan)
    owner = relay.call("hgc", "status")["owner"]
    require(owner["lock"] == relay.lock and owner["batches"] == batches, "wrong campaign")
    require(relay.call("storage", "health")["mount"] == owner["mount"], "wrong storage")
    binary = versions = cpu = None
    inputs = {}
    for batch in batches:
        args = []
        block = []
        if batch.startswith("qc-"):
            args = [binary]
        elif batch not in ("probe", "build"):
            run, tool = batch.split("-", 1)
            require(len(inputs) == 16 and tool in TOOLS, "incomplete eligibility panel")
            args = [binary, inputs[run], digest(cpu.encode()) if cpu else "first"]
        for item in relay.execute(batch, args, owner["mount"]):
            report = item["report"]
            status = report["status"]
            require(item["environment"]["queue"] == plan["queue"] and
                    item["environment"]["slots"] == plan["slots"], "wrong resource allocation")
            require(status in ("ok", "failed", "timeout"), f"{batch} halted: {status}")
            if batch == "probe":
                require(report["probe"] == relay.lock and status == "ok", "invalid probe")
            elif batch == "build":
                binary = report["mintx"]
                require(status == "ok" and re.fullmatch("[0-9a-f]{64}", binary), "build failed")
            elif batch.startswith("qc-"):
                run = batch[3:]
                require(status == "ok" and run == report["run"] and report["qc"]["passing"] >= TARGET
                        and report["versions"]["mintx-v3"][0] == binary, "eligibility failed")
                if versions is None:
                    versions = report["versions"]
                require(versions == report["versions"], "software changed between runs")
                inputs[run] = fingerprint(report)
            else:
                env = item["environment"]
                report["job"] = item["receipt"]["meta"]["identity"]["job"]
                if cpu is None:
                    cpu = env["cpu"]
                require(env["cpu"] == cpu and report["run"] == run and
                        report["metrics"]["tool"] == tool and fingerprint(report) == inputs[run],
                        "incomparable measurement")
                block.append(report)
        if block:
            print(json.dumps(dict(condition=batch, **summarize(block))), flush=True)


def main():
    require(sys.version_info >= (3, 11), "Python 3.11 or newer required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["audit", "preflight", "init", "start", "resume", "status", "verify"])
    parser.add_argument("--storage", choices=[STORAGE], help="authorized QNAP host")
    parser.add_argument("--run", help="mintx-phase1-... identifier from start")
    parser.add_argument("--unit", help="accepted unit to verify, e.g. probe")
    args = parser.parse_args()
    plan = audit()
    package = bundle(plan)
    batches = list(jobs(plan))
    print("frozen", plan["source_sha256"], "package", digest(package), flush=True)
    if args.action == "audit":
        print(len(plan["samples"]), "runs", plan["prior_pairs"], "prior pairs",
              sum(bool(s["shortfall"]) for s in plan["samples"]), "prior shortfalls",
              len(batches), "jobs including probe, build and QC")
        return
    if args.action == "preflight":
        relay = Relay(None, "mintx-phase1-" + "0"*24, package)
        print(json.dumps(relay.call("hgc", "preflight", data=plan), indent=2))
        return
    if (args.action in ("init", "start")) == bool(args.run):
        parser.error("supply --run only for status, verify and resume")
    if args.action == "verify" and args.unit not in {u for b in batches for u in units(b)}:
        parser.error("verify requires --unit with a scheduled unit name")
    if args.action != "status" and not args.storage:
        parser.error("the authorized --storage SSH alias is required")
    relay = Relay(args.storage, args.run or "mintx-phase1-02" + secrets.token_hex(11), package)
    print("campaign", relay.run, flush=True)
    if args.action == "init":
        initialize(relay, plan)
        print("installed, no jobs submitted")
    elif args.action == "status":
        record = relay.call("hgc", "status")
        print(json.dumps({k: v for k, v in record.items() if k != "owner"}, indent=2))
    elif args.action == "verify":
        print(json.dumps(relay.verify(args.unit), indent=2))
    else:
        campaign(relay, plan, args.action == "start")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, sp.SubprocessError) as exc:
        sys.exit("stopped: " + str(exc))
