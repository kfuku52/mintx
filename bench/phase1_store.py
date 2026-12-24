"""Shared node, relay and storage protocol. No SSH credentials or persistent agent."""
import hashlib
import json
import os
from pathlib import Path
import re
import secrets
import shutil
import stat
import subprocess as sp
import sys
import time
import zipfile

ARCHIVE = Path("/mnt/benchmark-storage/user/mintx-archive")
WORK = Path.home() / "benchmark_work"
CHUNK = 1024 * 1024


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(stream):
    h = hashlib.sha256()
    for block in iter(lambda: stream.read(CHUNK), b""):
        h.update(block)
    return h.hexdigest()


def sha(path):
    with path.open("rb") as f:
        return digest(f)


def regular(path):
    st = path.lstat()
    check(stat.S_ISREG(st.st_mode) and st.st_nlink == 1, "not an owned single file")
    return [st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns]


def directory(path):
    check(path.resolve(strict=True) == path and path.is_dir(), "unsafe directory")
    return path


def create(path, data):
    with path.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())


def load(path):
    regular(path)
    return json.loads(path.read_bytes())


def put(path, obj):
    create(path, json.dumps(obj, sort_keys=True).encode())


def mount():
    directory(ARCHIVE)
    fields = sp.check_output(["findmnt", "-n", "-T", str(ARCHIVE), "-o",
                              "TARGET,FSTYPE,SOURCE"], text=True).split()
    target, kind, source = fields
    point = Path(target)
    check(point in (Path("/mnt/benchmark-storage"), ARCHIVE.parent, ARCHIVE)
          and kind in ("nfs", "nfs4", "cifs", "smb3") and os.path.ismount(point)
          and point.stat().st_dev == ARCHIVE.stat().st_dev
          and (":/" in source if kind.startswith("nfs") else source.startswith("//")),
          "QNAP network mount required")
    return hashlib.sha256(" ".join(fields).encode()).hexdigest()


def verify_zip(path, meta):
    check(regular(path)[2] == meta["size"] and sha(path) == meta["sha256"], "archive hash mismatch")
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        manifest = json.loads(z.read("manifest.json"))
        check(manifest["identity"] == meta["identity"] and
              sorted(names) == sorted(["manifest.json", *manifest["files"]]) and
              "report.json" in names, "archive inventory mismatch")
        for name, h in manifest["files"].items():
            check(not name.startswith("/") and ".." not in Path(name).parts
                  and name != "manifest.json", "unsafe member")
            with z.open(name) as f:
                check(digest(f) == h, "member hash mismatch")
        report = json.loads(z.read("report.json"))
        check(report["status"] == meta["status"], "status mismatch")
        if meta["status"] == "ok" and meta["identity"]["unit"] == "build":
            check(manifest["files"]["mintx"] == report["mintx"], "build binary mismatch")
        if meta["status"] == "ok" and meta["identity"]["unit"].startswith("qc-"):
            check(manifest["files"]["eligible.json"] == report["expression"]["eligible_sha256"],
                  "expression denominator mismatch")
        if "metrics" in report and report["status"] == "ok":
            m = report["metrics"]
            check(manifest["files"]["assemblies/" + m["tool"] + ".fa"] == m["assembly_sha256"],
                  "assembly mismatch")
    return report


def pack(result, path, identity):
    entries = {}
    with zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED, compresslevel=2) as z:
        for file in sorted(result.rglob("*")):
            check(not file.is_symlink(), "link in result")
            if file.is_dir() or file.relative_to(result).parts[0] == "tmp":
                continue
            regular(file)
            name = str(file.relative_to(result))
            entries[name] = sha(file)
            z.write(file, name)
        z.writestr("manifest.json", json.dumps(dict(identity=identity, files=entries)))
    info = load(result/"report.json")
    meta = dict(identity=identity, size=path.stat().st_size, sha256=sha(path), status=info["status"])
    verify_zip(path, meta)
    return meta


def receive(root, meta, stream):
    """Never reuse a partial write. The verified receipt is the commit point."""
    unit = meta["identity"]["unit"]
    receipt = root / (unit + ".verified")
    if receipt.exists():
        record = load(receipt)
        check(record["meta"] == meta, "archive conflict")
        name = record["file"]
        check(re.fullmatch(re.escape(unit) + r"\.[0-9a-f]{32}\.zip", name), "unsafe receipt")
        path = root / name
        if stream is not None:
            check(digest(stream) == meta["sha256"], "different retry bytes")
    else:
        check(stream is not None, "missing receipt")
        path = root / (unit + "." + secrets.token_hex(16) + ".zip")
        with path.open("xb") as f:
            shutil.copyfileobj(stream, f, CHUNK)
            f.flush()
            os.fsync(f.fileno())
        verify_zip(path, meta)
        record = dict(file=path.name, meta=meta)
        put(receipt, record)
        check(load(receipt) == record, "receipt readback failed")
    report = verify_zip(path, meta)
    with zipfile.ZipFile(path) as z:
        environment = json.loads(z.read("environment.json"))
    return dict(receipt=record, report=report, environment=environment)


def storage(action, run, lock, unit, meta):
    current = mount()
    root = ARCHIVE/run
    if action == "init":
        root.mkdir(mode=0o700)
        put(root/"owner", dict(lock=lock, mount=current))
    directory(root)
    check(load(root/"owner") == dict(lock=lock, mount=current), "mount or run changed")
    os.chdir(root)  # Pin the destination while writing relative files.
    check(Path.cwd() == root and mount() == current, "mount changed during open")
    if action in ("init", "health"):
        data = secrets.token_bytes(64)
        probe = Path("probe." + secrets.token_hex(16))
        create(probe, data)
        check(probe.read_bytes() == data, "QNAP write/read probe failed")
        result = dict(mount=current, probe=sha(probe))
    else:
        check(action in ("receive", "verify"), "invalid archive action")
        validate(meta, run, lock, unit)
        result = receive(Path("."), meta, sys.stdin.buffer if action == "receive" else None)
    check(mount() == current and Path.cwd() == root, "mount lost during transfer")
    return result


def validate(meta, run, lock, unit):
    who = meta["identity"]
    check(who["run"] == run and who["unit"] == unit and who["lock"] == lock and
          re.fullmatch("[0-9]+", who["job"]) and re.fullmatch("[0-9a-f]{64}", meta["sha256"])
          and meta["size"] > 0, "wrong stage identity")


def stage_result(result, stage, ident):
    local = result.parent / (ident["unit"] + ".zip")
    meta = pack(result, local, ident)
    dest = stage/local.name
    # One exclusive regular payload. Compute its hash while copying, off the login node.
    h = hashlib.sha256()
    with dest.open("xb") as f, local.open("rb") as src:
        start = time.monotonic()
        for block in iter(lambda: src.read(CHUNK), b""):
            h.update(block)
            f.write(block)
            delay = f.tell() / (20 * CHUNK) - (time.monotonic() - start)
            if delay > 0:
                time.sleep(delay)
        f.flush()
        os.fsync(f.fileno())
    check(h.hexdigest() == meta["sha256"], "changed bundle")
    # Lustre clients can use different device numbers for the same mount.
    record = dict(meta=meta, stamp=regular(dest)[1:])
    put(stage/(ident["unit"] + ".ready"), record)


def release(stage, unit, record, receipt):
    """An interrupted cleanup can resume after a new full destination check."""
    check(receipt["meta"] == record["meta"] and record["meta"]["identity"]["unit"] == unit,
          "receipt not for this stage")
    path = stage/(unit + ".zip")
    marker = stage/(unit + ".accepted")
    if marker.exists():
        check(load(marker) == receipt, "receipt changed")
    else:
        check(regular(path)[1:] == record["stamp"], "unexpected stage contents")
        put(marker, receipt)
    if os.path.lexists(path):
        check(regular(path)[1:] == record["stamp"], "refuse changed stage")
        path.unlink()
    check(not os.path.lexists(path), "cleanup incomplete")
    ack = stage/(unit + ".ack")
    if not ack.exists():
        put(ack, receipt)
    check(load(ack) == receipt, "ack conflict")
    return dict(clean=True, sha256=receipt["meta"]["sha256"])


def preflight(work, plan):
    """Login-side metadata only. Never stream prior FASTQs or index data here."""
    panel = work/"mintx-panel-20261222.57ymyxGT"
    cache = work/"mintx-spectrum-20261224.KnlAVfZ7"
    assets = panel/"source_data/assets"
    for name in ("rsync", "qsub", "qstat"):
        check(shutil.which(name), name + " unavailable")
    for path in [Path.home()/"genegalleon/genegalleon.sif", assets/"mintx.tar.gz",
                 assets/"bin/tl/TransLiG", cache/"inputs.tgz", cache/"toolchain.sha",
                 cache/"locked.tsv", *(assets/(t+"-1.94.0-x86_64-unknown-linux-gnu.tar.xz")
                                         for t in ("cargo","rust-std","rustc"))]:
        check(path.is_file() and os.access(path, os.R_OK), "missing asset " + path.name)
    check(sha(panel/"panel.json") == plan["hashes"]["work/next-20261222/cluster/panel.json"],
          "prior panel identity")
    qc = []
    size = 0
    for row in plan["samples"]:
        run = row["run"]
        prior = json.loads((panel/"ready"/run/"qc.json").read_bytes())
        check(prior == row["prior_qc"], run + " prior QC mismatch")
        qc.append(prior)
        check(sha(panel/"index"/str(row["position"])/"index.json") == row["index_sha256"],
              run + " index metadata mismatch")
        check((panel/"refs"/row["accession"]/"reference.json").is_file(), "missing reference")
        for i, mate in enumerate(row["raw"], 1):
            path = panel/"data"/f"{run}_{i}.fastq.gz"
            check(path.is_file() and path.stat().st_size == mate["bytes"], run + " compressed size")
            size += mate["bytes"]
    return dict(runs=len(qc), mates=len(qc)*2, compressed_bytes=size,
                prior_pairs=sum(q["pairs"] for q in qc), minimum_prior_pairs=min(q["pairs"] for q in qc),
                prior_qc_sha256=hashlib.sha256(json.dumps(qc,sort_keys=True).encode()).hexdigest(),
                fresh_fastq_verified=False, dispatched=0)


def attempt(stage, trial):
    # Map a trial to the immutable submission which owns it, even on replay.
    for start in range(trial, 0, -1):
        if (stage/f"node.{start}.sh").exists():
            return f".{start}"
    return ""


def confirmed(stage, run, lock, unit):
    receipt = load(stage/(unit+".ack"))
    validate(receipt["meta"], run, lock, unit)
    check(receipt == load(stage/(unit+".accepted")) and
          receipt["meta"] == load(stage/(unit+".ready"))["meta"], "cleanup records differ")
    check(not os.path.lexists(stage/(unit+".zip")), "cleanup still pending")
    return receipt


def hgc(action, run, lock, unit, args):
    work = WORK.resolve(strict=True)
    if action == "preflight":
        return preflight(work, args)
    root = work/run
    if action == "install":
        directory(work)
        root.mkdir(mode=0o700)
        source = root/"code.tgz"
        with source.open("xb") as out:
            shutil.copyfileobj(sys.stdin.buffer, out)
        check(sha(source) == lock, "changed code")
        put(root/"owner", args)
    directory(root)
    owner = load(root/"owner")
    check(owner["lock"] == lock, "wrong snapshot")
    if action in ("install", "status"):
        return dict(owner=owner, jobs={str(p.relative_to(root)): p.read_text().strip()
                                      for p in root.glob("*/id*")},
                    exits={str(p.relative_to(root)): p.read_text().strip() for p in root.glob("*/exit*")},
                    accepted=[p.stem for p in root.glob("*/*.ack")])
    batch, _, suffix = unit.partition(".")
    trial = int(suffix or 0)
    index = owner["batches"].index(batch)
    stage = root/batch
    if action == "submit":
        if index:
            previous = owner["batches"][index-1]
            directory(root/previous)
            exit_file = root/previous/("exit" + attempt(root/previous, 3))
            check(exit_file.read_text().strip() == "0", "previous job incomplete")
            single = previous in ("probe", "build") or previous.startswith("qc-")
            prior_units = [previous] if single else [previous+"."+str(i) for i in range(4)]
            for name in prior_units:
                confirmed(root/previous, run, lock, name)
        tag = ""
        if trial:
            # Only a timed-out ACK wait can continue, and only after re-verifying
            # every previous receipt. Keep interrupted timings separate.
            directory(stage)
            old = attempt(stage, trial-1)
            check((stage/("exit"+old)).read_text().strip() == "75", "not an ACK timeout")
            for i in range(trial):
                key = f"{batch}.{i}"
                confirmed(stage, run, lock, key)
            check(not any(stage.glob(unit+".*")), "nonempty next unit")
            tag = "." + suffix
        else:
            stage.mkdir(mode=0o700)
        # mjobs.q also offers EPYC. Keep the exact model gate on each measured block.
        cmd = ["qsub", "-terse", "-cwd", "-S", "/bin/bash", "-l",
               "mjob,cpu_arch=xeon,mem_req=5G,s_vmem=5G,h_rt=17:00:00", "-pe", "def_slot", "4",
               "-q", "mjobs.q", "-N", "mxPhase1", "-j", "y", "-o", f"scheduler{tag}.log"]
        script = sys.stdin.buffer.read()
        check(hashlib.sha256(script).hexdigest() == owner["script"], "changed node script")
        # Exclusive script creation fences concurrent resumes and uncertain submissions.
        name = f"node{tag}.sh"
        create(stage/name, script)
        jid = sp.check_output(cmd + [name, batch, lock, str(trial), *args], cwd=stage).decode().strip()
        check(jid.isdigit(), "ambiguous submission")
        create(stage/("id"+tag), jid.encode())
        return jid
    if not stage.exists() and action == "poll":
        return dict(state="absent")
    directory(stage)
    tag = attempt(stage, trial)
    id_file = stage/("id"+tag)
    check(id_file.exists(), "uncertain submission, reconcile job ID before any retry")
    jid = id_file.read_text().strip()
    check(jid.isdigit(), "invalid job ID")
    dest = stage/(unit+".zip")
    ready = stage/(unit+".ready")
    ack = stage/(unit+".ack")
    exit_file = stage/("exit"+tag)
    code = exit_file.read_text().strip() if exit_file.exists() else None
    if action == "alive":
        if code is None:
            check(sp.run(["qstat", "-j", jid], stdout=sp.DEVNULL).returncode == 0,
                  f"job {jid} missing without exit marker, check scheduler accounting")
        return dict(job=jid)
    if not ready.exists():
        check(action == "poll", "stage not ready")
        if trial and code == "75" and tag != "." + suffix:
            return dict(state="absent")
        return dict(state="waiting", job=jid, exit=code)
    record = load(ready)
    meta = record["meta"]
    validate(meta, run, lock, unit)
    check(meta["identity"]["job"] == jid, "wrong scheduler job")
    if action == "poll":
        accepted = confirmed(stage, run, lock, unit) if ack.exists() else None
        return dict(state="archived" if accepted else "ready", job=jid, meta=meta, exit=code,
                    pending=os.path.lexists(dest), ack=accepted)
    if action == "stream":
        check(meta == args and regular(dest)[1:] == record["stamp"], "payload changed")
        with dest.open("rb") as f:
            shutil.copyfileobj(f, sys.stdout.buffer, CHUNK)
        check(regular(dest)[1:] == record["stamp"], "stage changed during transfer")
        return None
    check(action == "release", "unknown action")
    return release(stage, unit, record, args)


def main():
    os.umask(0o077)
    action, run, lock, unit, raw = sys.argv[1:]
    check(re.fullmatch("mintx-phase1-[0-9a-f]{24}", run) and re.fullmatch("[0-9a-f]{64}", lock)
          and re.fullmatch(r"[A-Za-z0-9-]+(?:\.[0-3])?", unit), "invalid path")
    args = json.loads(raw)
    if action in ("init", "health", "receive", "verify"):
        response = storage(action, run, lock, unit, args)
    else:
        response = hgc(action, run, lock, unit, args)
    if response is not None:
        print(json.dumps(response))


if __name__ == "__main__":
    main()
