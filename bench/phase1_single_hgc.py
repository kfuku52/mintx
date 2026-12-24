"""SHIROKANE metadata and exclusive single-trial submission for one existing run."""
import hashlib
import json
import os
import pwd
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import phase1_store as store
from phase1_store import check, directory, load, regular, sha

RUN = "mintx-phase1-02e2ce601ec4502842b62776"
PACKAGE = "b627c293ac8f32f6535d5c69cd371af0902b77cb5b1ff63700f01feb628c186c"
SCRIPT = "a796aa000a7d526b790551ffece4f4a72a25f7d5cde3bf8197f0f5b4dc3972aa"
OWNER = "ccf396fb232810c805e7c5baee2e219fd35f4b82bade939d4ba0b4de157883d3"
BINARY = "a276e85ec2ba447bfd96a4bb7fd516b2b7e86e4629ea0af9f48ec4a779f959ff"
CPU = "adc8257ca49fc57a3c673be6e3ed1a684b6d27201f642eb8df2bc41baa44f9ef"
INPUTS = "6ed9e50a4ca680e2261bc77d7c348d5ad115f82c495cc29d6057f187707af962"
FIRST = "SRR8306012-rnaspades"
FENCE = "single-v1.json"
CONTRACT = "defd25008a85138c7854b463558df99f47c849be3e49aba4f34d82c6a2b19d0f"
CUTOFF = 22  # probe, build, 16 QCs, then four rice jobs


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True).encode()).hexdigest()


def units(index, batch):
    if index < 18:
        return [batch]
    return [f"{batch}.{i}" for i in (range(4) if index < CUTOFF else [3])]


def pinned(path, expected):
    regular(path)
    check(sha(path) == expected, "changed " + path.name)


def scheduler():
    user = pwd.getpwuid(os.getuid()).pw_name
    xml = subprocess.check_output(["qstat", "-xml", "-u", user])
    root = ET.fromstring(xml)
    check(root.tag == "job_info" and root.find("queue_info") is not None, "unknown qstat format")
    return [(j.findtext("JB_job_number"), j.findtext("state")) for j in root.iter("job_list")
            if j.findtext("JB_name") == "mxPhase1"]


def snapshot(root):
    """The empty reservation is the ONLY valid stage without a job ID."""
    directory(root)
    for name, expected in [("owner", OWNER), ("code.tgz", PACKAGE), ("mintx", BINARY)]:
        pinned(root/name, expected)
    owner = load(root/"owner")
    batches = owner["batches"]
    check(owner["lock"] == PACKAGE and owner["script"] == SCRIPT and batches[CUTOFF] == FIRST,
          "different study")
    fence = directory(root/FIRST)/FENCE
    pinned(fence, CONTRACT)
    spec = load(fence)
    ids, exits = {}, {}
    entries = {p.name for p in root.iterdir()} - {"code.tgz", "mintx", "owner"}
    check(entries == set(batches[:len(entries)]) and len(entries) > CUTOFF, "unexpected batch layout")
    for i, batch in enumerate(batches[:len(entries)]):
        stage = directory(root/batch)
        names = {p.name for p in stage.iterdir()}
        if batch == FIRST and names == {FENCE}:
            check(i == len(entries)-1, "skipped reservation")
            break
        tag = "" if i < CUTOFF else ".3"
        script, jid, end = "node"+tag+".sh", "id"+tag, "exit"+tag
        check({script, jid} <= names, "uncertain submission for " + batch)
        allowed = {script, jid, end, "scheduler"+tag+".log"}
        if batch == FIRST:
            allowed.add(FENCE)
        if batch.startswith("qc-"):
            allowed.add("eligible.json")
        for unit in units(i, batch):
            allowed.update(unit+"."+ext for ext in ("ready", "zip", "accepted", "ack"))
        check(names <= allowed, "unexpected records for " + batch)
        pinned(stage/script, SCRIPT)
        regular(stage/jid)
        job = (stage/jid).read_text().strip()
        check(re.fullmatch("[0-9]+", job) and job not in ids.values(), "invalid job ID")
        ids[batch] = job
        if end in names:
            regular(stage/end)
            exits[batch] = (stage/end).read_text().strip()
    prefix = {b: ids[b] for b in batches[:CUTOFF]}
    check(spec == dict(campaign=RUN, owner_sha256=OWNER, prefix=prefix, first=FIRST,
                       select=1, begin=3, warmups=0, measurements=1), "wrong cutover")
    check(all(exits.get(b) == "0" for b in batches[:len(ids)-1]), "incomplete prior job")
    active = scheduler()
    check(not active or (len(active) == 1 and active[0][0] == ids[batches[len(ids)-1]]),
          "unexpected active job")
    return dict(owner=owner, jobs=ids, exits=exits, active=active)


def submit(root, unit, request, script):
    state = snapshot(root)
    batches = state["owner"]["batches"]
    n = len(state["jobs"])
    check(n < len(batches) and unit == batches[n]+".3", "not the next single")
    check(not state["active"] and all(state["exits"].get(b) == "0" for b in batches[:n]),
          "previous job still active or failed")
    prior = []
    for i, b in enumerate(batches[:n]):
        for u in units(i, b):
            receipt = store.confirmed(root/b, RUN, PACKAGE, u)
            check(receipt["meta"]["identity"]["job"] == state["jobs"][b], "wrong job receipt")
            prior.append(receipt)
    check(digest(prior) == request["proof"], "handoffs changed since QNAP verification")
    check(hashlib.sha256(script).hexdigest() == SCRIPT, "changed submission script")
    batch = batches[n]
    inputs = request["inputs"]
    check(digest(inputs) == INPUTS, "different QC fingerprints")
    fingerprint = inputs[batch.split("-", 1)[0]]
    stage = root/batch
    if batch != FIRST:
        stage.mkdir(mode=0o700)
    # The first stage already excludes all legacy submissions. Never reuse a
    # script fence, even if qsub timed out and an ID has not appeared.
    store.create(stage/"node.3.sh", script)
    cmd = ["qsub", "-terse", "-cwd", "-S", "/bin/bash", "-l",
           "mjob,cpu_arch=xeon,mem_req=5G,s_vmem=5G,h_rt=17:00:00", "-pe", "def_slot", "4",
           "-q", "mjobs.q", "-N", "mxPhase1", "-j", "y", "-o", "scheduler.3.log",
           "node.3.sh", batch, PACKAGE, "3", BINARY, fingerprint, CPU]
    jid = subprocess.check_output(cmd, cwd=stage).decode().strip()
    check(re.fullmatch("[0-9]+", jid) and jid not in state["jobs"].values(), "ambiguous qsub")
    store.create(stage/"id.3", jid.encode())
    return jid


def main():
    os.umask(0o077)
    action, run, lock, unit, data = sys.argv[1:]
    check((run, lock) == (RUN, PACKAGE), "wrong campaign")
    root = store.WORK.resolve(strict=True)/RUN
    if action == "status":
        result = snapshot(root)
    else:
        check(action == "submit", "unsupported action")
        result = submit(root, unit, json.loads(data), sys.stdin.buffer.read())
    print(json.dumps(result))


if __name__ == "__main__":
    main()
