"""Freeze the supplied source tree and cross-check the original panel and QC."""
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
COMMIT = "b539291267ec5f771d1eb2b82a1002069af696c0"
SOURCE = "b7e4a1b267ce32490b2bda0ae1c8197f038603b6b26fe5c46a51e3028c1eef2e"
PRIOR = "8f7c8bd926f9929901dd713a4d50857d9f22a6959b4301583223da29bdf56ac3"
IMAGE = "9d0ab4221e9a3c1ddeae072f30c983a0a99858e56b9fd250cd73a02ec0e07037"
TOOLS = ("mintx-v3", "rnaspades", "translig", "rnabloom")
RUNNER = "bench/run_real_rnaseq_assemblers.py"
MODULES = [RUNNER, "bench/sample_nested_pairs.py", "bench/one_to_one_recovery.py",
           "bench/prokaryotic_recovery.py", "bench/evaluate_real_rnaseq_assemblies.py"]
SMALL, TARGET, SEED = 1_000_000, 5_000_000, 20261221
PANEL = "work/next-20261222/cluster/panel.json"
LOW = "docs/evidence/v3_low_depth_2026-12-22.json"
REFERENCES = "docs/evidence/v3_low_depth_panel_2026-12-22.json"
CANDIDATES = "docs/v3_multispecies_candidates.tsv"
LOCK = ROOT / "docs/evidence/phase1_lock.json"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def encode(obj):
    return (json.dumps(obj, indent=2) + "\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source_files():
    paths = [ROOT / "Cargo.lock", ROOT / "Cargo.toml"]
    for folder in ("crates", "src", "tests"):
        paths.extend(p for p in (ROOT / folder).rglob("*") if p.is_file())
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted(paths)}


def source_hash(files):
    return digest("".join(f"{h}  {p}\n" for p, h in sorted(files.items())
                          if not p.startswith("tests/")).encode())


def check_row(i, row, record, ref, lock):
    run = row["run"]
    domain = "eukaryote" if ref["domain"] == "eukaryote" else "prokaryote"
    require(i == ref["position"] == record["position"] and
            run == ref["run"] == record["sample"] == row["run_accession"] and
            row["library_layout"] == "PAIRED" and row["library_strategy"] == "RNA-Seq"
            and row["domain"] == domain and row["study_accession"] == ref["study"]
            and ref["reference_comparison"] == record["reference_comparison"], run)
    acc = row["accession"]
    require(acc == ref["reference"]["assembly"] == ref["annotation"]["assembly"] and
            digest(encode(ref["reference"])) == lock[f"refs/{acc}/reference.json"] and
            digest(encode(ref["annotation"])) == ref["index_sha256"] ==
            lock[f"index/{i}/index.json"] == record["expression"]["db_sha256"], run + " reference")
    qc = record["qc"]
    md5 = [row[m + "_md5"] for m in ("r1", "r2")]
    require(qc["seed"] == SEED and qc["md5"] == md5 == ref["md5"] and
            [m["md5"] for m in record["raw"]] == md5 and
            [m["bytes"] for m in record["raw"]] == [int(row[m+"_bytes"]) for m in ("r1", "r2")]
            and [sum(hist.values()) for hist in qc["lengths"]] == [qc["pairs"]] * 2,
            run + " prior mate QC")
    for name in TOOLS:
        tool = record["tools"][name]
        require([tool[k+"_sha256"] for k in ("left", "right")] ==
                qc["samples"][str(SMALL)]["sha256"], run + " prior assembly input")
    return dict(position=i, run=run, group=ref["domain"], organism=domain,
                reference_comparison=ref["reference_comparison"], accession=acc,
                index_sha256=ref["index_sha256"], raw=record["raw"],
                prior_qc=qc, shortfall=max(0, TARGET-qc["pairs"]))


def freeze():
    files = source_files()
    require(source_hash(files) == SOURCE, "Mintx source changed")
    old, refs, panel = (json.loads((ROOT / p).read_bytes()) for p in (LOW, REFERENCES, PANEL))
    lock = old["lock"]
    hashes = {p: sha(ROOT / p) for p in [LOW, REFERENCES, PANEL, CANDIDATES, *MODULES]}
    require(hashes[LOW] == PRIOR and hashes[REFERENCES] == old["manifest_sha256"]
            and hashes[CANDIDATES] == refs["manifest_sha256"] == lock[Path(CANDIDATES).name]
            and hashes[PANEL] == lock["panel.json"], "panel lock changed")
    with (ROOT / CANDIDATES).open() as f:
        records = list(csv.DictReader(f, delimiter="\t"))
    rows = []
    for i, (v, r, ref) in enumerate(zip(panel, old["samples"], refs["samples"], strict=True), 1):
        candidate, = [x for x in records if x["run_accession"] == v["run"]]
        require(candidate.items() <= v.items(), "candidate mismatch")
        rows.append(check_row(i, v, r, ref, lock))
    require(len({s["run"] for s in rows}) == len(rows) == 16 and
            len({m["sha256"] for s in rows for m in s["raw"]}) == 32 and
            [s["group"] for s in rows] == ["eukaryote"]*8 + ["bacterium"]*5 + ["archaeon"]*3,
            "panel membership")
    external = {}
    for tool in TOOLS[1:]:
        (version, h), = {(r["tools"][tool]["version"], r["tools"][tool]["tool_sha256"])
                         for r in old["samples"]}
        external[tool] = dict(version=version, sha256=h)
    return dict(commit=COMMIT, source_sha256=SOURCE, cargo_lock=files["Cargo.lock"],
                tests_sha256=digest(encode({p: h for p, h in files.items() if p.startswith("tests/")})),
                hashes=hashes, image_sha256=IMAGE, external=external,
                target=TARGET, seed=SEED, methods=list(TOOLS), queue="mjobs.q", slots=4,
                gb_per_slot=5, max_jobs=1, job_hours=17, tool_minutes=180,
                warmups=1, measurements=3, prior_pairs=sum(s["prior_qc"]["pairs"] for s in rows),
                prior_bytes=sum(m["bytes"] for s in rows for m in s["raw"]), samples=rows)


def jobs(plan):
    require(not any(s["shortfall"] for s in plan["samples"]), "prior panel shortfall")
    yield "probe"
    yield "build"
    for s in plan["samples"]:
        yield "qc-" + s["run"]
    for i, s in enumerate(plan["samples"]):
        start = i % len(TOOLS)
        for name in TOOLS[start:] + TOOLS[:start]:
            yield s["run"] + "-" + name


def audit():
    plan = freeze()
    require(encode(plan) == LOCK.read_bytes(), "frozen evidence mismatch")
    return plan
