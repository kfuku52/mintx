"""List prospective MinTx panels or join them to the local ENA candidate table."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

PANEL = Path(__file__).with_suffix(".tsv").resolve()
DOCS = PANEL.parents[1] / "docs"
CANDIDATES = DOCS / "v3_multispecies_candidates.tsv"
LOCK = DOCS / "evidence/phase1_lock.json"

RICE, MOUSE, FLY = "SRR12023559", "SRR32903297", "DRR351377"
RETAINED = {RICE, "SRR8306012", "SRR26924267", "SRR31059543"}
LEGACY = RETAINED | {"SRR9945457", "SRR10584696"}
CORE = RETAINED | {MOUSE, FLY}
# Sample A references in docs/v3_multispecies_plan.md, outside the Phase 1 lock.
ANIMALS = {MOUSE: "GCF_000001635.27", FLY: "GCF_000001215.4",
           "SRR2029856": "GCF_052040795.2"}
VIEWS = {"core": "core", "extended": None, "animals": "animal", "legacy": "legacy"}


def read_tsv(path, expected_hash=None):
    data = path.read_bytes()
    if expected_hash is not None and hashlib.sha256(data).hexdigest() != expected_hash:
        raise ValueError(f"{path.name} differs from the Phase 1 snapshot")
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t")
    rows = list(reader)
    fields = reader.fieldnames or []
    if (not rows or len(set(fields)) != len(fields)
            or any(None in r or None in r.values() for r in rows)):
        raise ValueError(f"invalid columns in {path.name}")
    return rows


def validate(rows, candidates, lock):
    phase1 = {s["run"]: s for s in lock["samples"] if s["group"] == "eukaryote"}
    if len(phase1) != 8 or not LEGACY.issubset(phase1):
        raise ValueError("unexpected Phase 1 eukaryotes")
    references = {run: s["accession"] for run, s in phase1.items()}
    references.update(ANIMALS)
    for field in ("run", "scientific_name", "gcf"):
        if len({r[field] for r in rows}) != len(rows):
            raise ValueError(f"duplicate {field} in panel")
    if len(rows) != 11 or {r["run"] for r in rows} != references.keys():
        raise ValueError("expected the eight Phase 1 eukaryotes and three animals")

    ena = {c["run_accession"]: c for c in candidates}
    if len(ena) != len(candidates):
        raise ValueError("duplicate ENA run")
    groups = dict(core=CORE, multicellular={RICE, *ANIMALS}, animal=ANIMALS,
                  legacy=LEGACY, phase1=phase1)
    sampling = dict(target_pairs=lock["target"], nested_pairs=1_000_000, seed=lock["seed"])
    records = []
    for row in rows:
        run = row["run"]
        if run not in ena:
            raise ValueError(f"{run} missing from ENA candidates")
        candidate = ena[run]
        if row["scientific_name"] != candidate["scientific_name"] or row["gcf"] != references[run]:
            raise ValueError(f"{run} species or assembly mismatch")
        if (candidate["library_layout"] != "PAIRED" or candidate["library_strategy"] != "RNA-Seq"
                or candidate["library_source"] != "TRANSCRIPTOMIC"):
            raise ValueError(f"{run} requires paired transcriptomic RNA-Seq")
        if run in phase1:
            mates = [(candidate[m + "_md5"], candidate[m + "_bytes"]) for m in ("r1", "r2")]
            if mates != [(m["md5"], str(m["bytes"])) for m in phase1[run]["raw"]]:
                raise ValueError(f"{run} mates differ from Phase 1")
        flags = {name: run in members for name, members in groups.items()}
        for key, value in {**flags, **sampling}.items():
            if row[key] != str(int(value)):
                raise ValueError(f"{run} incorrect {key}")
        # Preserve ENA strings and the Phase 1 runner's assembly and domain keys.
        record = dict(candidate, run=run, gcf=row["gcf"], accession=row["gcf"],
                      domain="eukaryote", **flags, **sampling)
        if run in ANIMALS:
            record.update(planned_trials=1, methods=lock["methods"])
        records.append(record)
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=VIEWS)
    parser.add_argument("--json", action="store_true", help="include sampling, GCF and ENA fields")
    args = parser.parse_args()
    try:
        lock = json.loads(LOCK.read_bytes())
        candidates = read_tsv(CANDIDATES, lock["hashes"]["docs/" + CANDIDATES.name])
        records = validate(read_tsv(PANEL), candidates, lock)
    except (OSError, ValueError, KeyError, csv.Error) as error:
        parser.error(str(error))
    flag = VIEWS[args.panel]
    selected = [r for r in records if flag is None or r[flag]]
    if args.json:
        print(json.dumps(selected, indent=2))
    else:
        for record in selected:
            print(record["run"])


if __name__ == "__main__":
    main()
