"""List MinTx panels or summarize their historical assembly trials offline."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import mean, median

PANEL = Path(__file__).with_suffix(".tsv").resolve()
DOCS = PANEL.parents[1] / "docs"
CANDIDATES = DOCS / "v3_multispecies_candidates.tsv"
EVIDENCE = DOCS / "evidence"
LOCK = EVIDENCE / "phase1_lock.json"

RICE, MOUSE, FLY = "SRR12023559", "SRR32903297", "DRR351377"
RETAINED = {RICE, "SRR8306012", "SRR26924267", "SRR31059543"}
LEGACY = RETAINED | {"SRR9945457", "SRR10584696"}
CORE = RETAINED | {MOUSE, FLY}
# Sample A references in docs/v3_multispecies_plan.md, outside the Phase 1 lock.
ANIMALS = {MOUSE: "GCF_000001635.27", FLY: "GCF_000001215.4",
           "SRR2029856": "GCF_052040795.2"}
VIEWS = {"core": "core", "extended": None, "animals": "animal", "legacy": "legacy"}
DEPTHS = ("5000000", "1000000")
VERSIONS = {"mintx-v3": "0.3.11", "rnaspades": "4.3.0", "translig": "1.3", "rnabloom": "2.0.1"}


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


def phase1_rows(runs):
    path = EVIDENCE / "phase1_completeness.tsv"
    snapshot = json.loads((EVIDENCE / "phase1_panel.json").read_bytes())
    digest = snapshot["sha256"][path.name]
    if not digest:
        raise ValueError("missing Phase 1 table hash")
    rows = read_tsv(path, digest)
    panel = snapshot["eukaryotes"]
    if panel["full"] != len(rows) or sorted(panel["matched_runs"]) != sorted(runs):
        raise ValueError("Phase 1 full observations differ from the panel")
    for row in rows:
        run, tool = row["run"], row["tool"]
        if (run not in runs or row["status"] != "ok"
                or row["job"] != snapshot["jobs"][f"{run}-{tool}"]):
            raise ValueError(f"{run} {tool} failed or mismatched Phase 1 observation")
    return rows


def animal_rows(animals, depth):
    def at_depth(name):
        for row in read_tsv(EVIDENCE / name):
            if row["read_pairs"] not in DEPTHS:
                raise ValueError(f"unexpected read depth in {name}")
            if row["read_pairs"] == depth:
                yield row

    status = {}
    for row in at_depth("animal_extension_status.tsv"):
        run = row["run"]
        if run in status or run not in animals:
            raise ValueError(f"{run} duplicate or unexpected animal status")
        if (row["species"] != animals[run]["scientific_name"]
                or row["reference"] != animals[run]["gcf"] or not row["assembly_job"]):
            raise ValueError(f"{run} animal status mismatch")
        status[run] = row
    if status.keys() != animals.keys():
        raise ValueError("missing animal status")

    for row in at_depth("animal_assemblies.tsv"):
        run, tool = row["run"], row["tool"]
        if run not in status or tool not in VERSIONS or status[run][tool] != "ok":
            raise ValueError(f"{run} {tool} failed or unexpected animal observation")
        check = status[run]
        if (any(row[k] != check[k] for k in ("species", "reference", "assembly_job"))
                or row["version"] != VERSIONS[tool] or row["threads"] != "4"):
            raise ValueError(f"{run} {tool} animal observation mismatch")
        if tool == "mintx-v3" and depth == "5000000":
            if (row["fasta_sha256"] != check["mintx_assembly_sha256"]
                    or row["version"] != check["mintx_assembly_version"]):
                raise ValueError(f"{run} MinTx assembly mismatch")
        yield dict(row, records=row["transcripts"], targets=row["eligible_targets"],
                   matches=row["bi90"], f1=row["bi90_f1_pct"], f1_95=row["bi95_f1_pct"],
                   seconds=row["wall_s"])


def trial_metrics(row, eligible):
    """Return counts, RNA recovery percentages and resource use for one full assembly."""
    label = f"{row['run']} {row['tool']}"
    records, matches = int(row["records"]), int(row["matches"])
    if records <= 0 or eligible <= 0 or not 0 <= matches <= min(records, eligible):
        raise ValueError(f"{label} invalid counts")
    total = records + eligible
    f1 = 200 * matches / total
    stored, f1_95 = float(row["f1"]), float(row["f1_95"])
    # Phase 1 rounds F1 to eight decimal places and the animal table to five.
    animal = row["run"] in ANIMALS
    tolerance = 5e-6 if animal else 5e-9
    if not 0 <= f1_95 <= stored <= 100 or abs(stored - f1) > tolerance:
        raise ValueError(f"{label} invalid F1")
    if animal:
        matches_95 = int(row["bi95"])
        if not 0 <= matches_95 <= matches or abs(f1_95 - 200 * matches_95 / total) > tolerance:
            raise ValueError(f"{label} inconsistent bi95 count")
    wall, rss = float(row["seconds"]), int(row["peak_rss_bytes"])
    if not math.isfinite(wall) or wall <= 0 or rss <= 0:
        raise ValueError(f"{label} invalid wall time or peak RSS")
    return (records, matches, 100 * matches / records, 100 * matches / eligible,
            f1, f1_95, wall, rss / 2**20)


def observations(records, lock, depth):
    """Validate the complete run-by-tool matrix before selecting a panel."""
    methods = lock["methods"]
    if methods != list(VERSIONS) or lock["target"] != 5_000_000 or lock["slots"] != 4:
        raise ValueError("unexpected Phase 1 settings")
    animals = {r["run"]: r for r in records if r["animal"]}
    runs = set(animals)
    rows = []
    if depth == "5000000":
        phase1 = {r["run"] for r in records if r["phase1"]}
        rows = phase1_rows(phase1)
        runs.update(phase1)
    rows.extend(animal_rows(animals, depth))

    targets = {}
    data = {}
    for row in rows:
        run, tool = row["run"], row["tool"]
        if (run, tool) in data:
            raise ValueError(f"{run} {tool} duplicate observation")
        if tool not in methods or row["trial"] != ("1" if run == RICE else "3"):
            raise ValueError(f"{run} {tool} unexpected trial")
        eligible = int(row["targets"])
        if targets.setdefault(run, eligible) != eligible:
            raise ValueError(f"{run} {tool} inconsistent eligible targets")
        data[run, tool] = trial_metrics(row, eligible)
    missing = {(run, tool) for run in runs for tool in methods} - data.keys()
    if missing:
        raise ValueError(f"missing observations for {sorted(missing)}")
    return data


def print_summary(panel, depth, selected, methods, data):
    print("panel", "read_pairs", "tool", "runs", "records", "matches", "precision_pct",
          "recall_pct", "f1_pct", "f1_95_pct", "median_wall_s", "median_peak_rss_mib", sep="\t")
    for tool in methods:
        rows = (data[r["run"], tool] for r in selected)
        records, matches, precision, recall, f1, f1_95, wall, rss = zip(*rows)
        values = mean(precision), mean(recall), mean(f1), mean(f1_95), median(wall), median(rss)
        print(panel, depth, tool, len(selected), sum(records), sum(matches),
              *(f"{v:.8f}" for v in values), sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=VIEWS)
    output = parser.add_mutually_exclusive_group()
    output.add_argument("--json", action="store_true", help="include sampling, GCF and ENA fields")
    output.add_argument("--summary", choices=DEPTHS,
                        help="summarize matched trials as TSV (1000000 only for animals)")
    args = parser.parse_args()
    if args.summary == "1000000" and args.panel != "animals":
        parser.error("incomplete panel at 1000000 pairs (only animals have matched trials)")
    try:
        lock = json.loads(LOCK.read_bytes())
        candidates = read_tsv(CANDIDATES, lock["hashes"]["docs/" + CANDIDATES.name])
        records = validate(read_tsv(PANEL), candidates, lock)
        if args.summary:
            data = observations(records, lock, args.summary)
    except (KeyError, TypeError) as error:
        parser.error(f"missing or malformed panel or evidence field ({error})")
    except (OSError, ValueError, csv.Error, OverflowError) as error:
        parser.error(str(error))
    flag = VIEWS[args.panel]
    selected = [r for r in records if flag is None or r[flag]]
    if args.summary:
        print_summary(args.panel, args.summary, selected, lock["methods"], data)
    elif args.json:
        print(json.dumps(selected, indent=2))
    else:
        for record in selected:
            print(record["run"])


if __name__ == "__main__":
    main()
