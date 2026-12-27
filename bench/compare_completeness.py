"""Compare MinTx full-set calls with an official transcriptome BUSCO 6 table.

Missed means BUSCO only and extra means MinTx only. ID counts include only
complete (S/D) hits, once per transcript per marker. extra_top_ids counts
all extra IDs tied for the highest MinTx score on their marker. Callers must
verify that both reports used the same source FASTA and lineage release.
"""

import argparse
import csv
import gzip
import math
import re
import sys
from collections import Counter
from datetime import date
from decimal import Decimal, InvalidOperation
from pathlib import Path
from zlib import error as ZlibError

BUSCO_STATUS = {"Complete": "S", "Duplicated": "D", "Fragmented": "F", "Missing": "M"}
BUSCO_COLUMNS = "# Busco id\tStatus\tSequence\tScore\tLength"
METADATA = (
    "estimator",
    "lineage",
    "creation_date",
    "n",
    "mintx_version",
    "source_sha256",
    "genetic_code",
)


def open_report(path):
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def table(path, required):
    """Keep empty annotations, but never lose fields to duplicate or short rows."""
    with open_report(path) as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows, [])
        if len(header) != len(set(header)) or any(not k.strip() for k in header):
            raise ValueError(f"{path}: duplicate or empty column")
        for name in required.split():
            if name not in header:
                raise ValueError(f"{path}: missing {name} column")
        for row in rows:
            if len(row) != len(header):
                raise ValueError(f"{path}:{rows.line_num}: wrong number of fields")
            yield dict(zip(header, row))


def check_metadata(full, row, where):
    for key in METADATA:
        if (
            key in full
            and key in row
            and (not row[key].strip() or row[key] != full[key])
        ):
            raise ValueError(f"{where}: missing or mixed {key}")


def read_summary(path):
    rows = list(table(path, "set estimator lineage creation_date n C S D F M"))
    sets = [row["set"].strip() for row in rows]
    if sets.count("full") != 1 or len(sets) > 2 or "" in sets:
        raise ValueError(f"{path}: expected one full set and at most one other set")
    full = rows[sets.index("full")]
    for row in rows:
        check_metadata(full, row, path)
        if not all(row[k].isdecimal() for k in "nCSDFM"):
            raise ValueError(f"{path}: invalid counts")
        n, c, s, d, f, m = (int(row[k]) for k in "nCSDFM")
        if not n or c != s + d or n != c + f + m:
            raise ValueError(f"{path}: inconsistent counts")
    return full


def number(value, where):
    # Compare scores exactly as reported. Rounding can introduce false ties.
    try:
        x = Decimal(value)
    except InvalidOperation as error:
        raise ValueError(f"{where}: invalid number {value!r}") from error
    if not math.isfinite(x) or x < 0 or "_" in value or value.strip() != value:
        raise ValueError(f"{where}: invalid score or coverage {value!r}")
    return x


def annotations(value):
    return value.split(";") if value else []


def read_markers(path, summary):
    calls = {}
    for row in table(path, "marker_id full_status full_hit_ids full_score estimator"):
        marker, status = row["marker_id"], row["full_status"]
        where = f"{path}:{marker}"
        if not re.fullmatch(r"\S+", marker) or marker in calls:
            raise ValueError(f"{where}: invalid or duplicate marker")
        check_metadata(summary, row, where)
        # Split before decoding, and decode %25 last so %253B stays literal %3B.
        ids = [
            s.replace("%3B", ";").replace("%25", "%")
            for s in annotations(row["full_hit_ids"])
        ]
        n = len(ids)
        valid = {"S": n == 1, "D": n >= 2, "F": n >= 1, "M": n == 0}
        if not valid.get(status):
            raise ValueError(f"{where}: invalid full_status {status!r} for {n} hits")
        if len(set(ids)) != n or any(not re.fullmatch(r"\S+", s) for s in ids):
            raise ValueError(f"{where}: invalid or duplicate hit IDs")
        scores = [number(s, where) for s in annotations(row["full_score"])]
        if len(scores) != n:
            raise ValueError(f"{where}: expected one score per hit")
        if "full_coverage" in row:
            coverage = annotations(row["full_coverage"])
            if len(coverage) != n or any(number(c, where) > 1 for c in coverage):
                raise ValueError(f"{where}: invalid full_coverage")
        calls[marker] = status, dict(zip(ids, scores)) if status in "SD" else {}
    counts = Counter(status for status, _ in calls.values())
    if any(counts[k] != int(summary[k]) for k in "SDFM"):
        raise ValueError(f"{path}: full status counts differ from summary")
    return calls


def busco_header(stream, summary):
    version = next(stream, "").strip()
    if not re.fullmatch(r"# BUSCO version is: 6\.\d+\.\d+", version):
        raise ValueError("expected BUSCO version 6")
    metadata = re.fullmatch(
        r"# The lineage dataset is: (\S+) \(Creation date: (\d{4}-\d\d-\d\d), "
        r"number of genomes: [1-9]\d*, number of BUSCOs: (\d+)\)",
        next(stream, "").strip(),
    )
    expected = summary["lineage"], summary["creation_date"], summary["n"]
    if not metadata or metadata.groups() != expected:
        raise ValueError("missing or inconsistent BUSCO lineage, creation date or n")
    date.fromisoformat(summary["creation_date"])
    header = next(stream, "").rstrip("\r\n")
    if header not in (BUSCO_COLUMNS, BUSCO_COLUMNS + "\tOrthoDB url\tDescription"):
        raise ValueError("expected transcriptome BUSCO columns")
    return len(header.split("\t"))


def read_busco(path, summary):
    groups = {}
    with open_report(path) as stream:
        width = busco_header(stream, summary)
        for i, line in enumerate(stream, 4):
            fields = line.rstrip("\r\n").split("\t")
            where = f"{path}:{i}"
            status = BUSCO_STATUS.get(fields[1]) if len(fields) >= 2 else None
            marker = fields[0]
            if not status or not re.fullmatch(r"\S+", marker):
                raise ValueError(f"{where}: invalid BUSCO marker or status")
            locus = None
            if status == "M":
                if len(fields) not in (2, width) or any(fields[2:]):
                    raise ValueError(f"{where}: annotated Missing marker")
            else:
                if len(fields) != width or not re.fullmatch(r"[1-9]\d*", fields[4]):
                    raise ValueError(f"{where}: invalid BUSCO hit or length")
                number(fields[3], where)
                match = re.fullmatch(r"(\S+):([+-]?\d+)-([+-]?\d+)", fields[2])
                if not match:
                    raise ValueError(f"{where}: invalid transcript coordinates")
                locus = match[1], int(match[2]), int(match[3])
            previous, loci = groups.setdefault(marker, (status, set()))
            if status != previous or locus in loci:
                raise ValueError(f"{where}: mixed calls or repeated locus for {marker}")
            loci.add(locus)

    calls = {}
    for marker, (status, loci) in groups.items():
        # D counts loci, even when several belong to the same transcript.
        if (status == "D") != (len(loci) > 1):
            raise ValueError(f"{path}:{marker}: wrong number of {status} rows")
        ids = {locus[0] for locus in loci} if status in "SD" else set()
        calls[marker] = status, ids
    return calls


def compare(summary, markers, busco):
    """Return aggregate counts and the contributing rows in marker ID order."""
    full = read_summary(summary)
    mintx = read_markers(markers, full)
    official = read_busco(busco, full)
    if mintx.keys() != official.keys():
        raise ValueError("MinTx and BUSCO marker sets differ")

    totals = Counter(n=len(mintx))
    rows = []
    for marker in sorted(mintx):
        m, scores = mintx[marker]
        b, ids = official[marker]
        extra = scores.keys() - ids
        top = max(scores.values(), default=None)
        counts = {
            "complete_missed": int(b in "SD" and m not in "SD"),
            "complete_extra": int(m in "SD" and b not in "SD"),
            "duplicate_missed": int(b == "D" and m != "D"),
            "duplicate_extra": int(m == "D" and b != "D"),
            "exact_calls": int(m == b),
            "shared_ids": len(scores.keys() & ids),
            "missed_ids": len(ids - scores.keys()),
            "extra_ids": len(extra),
            "both_D": int(m == b == "D"),
            "exact_D_sets": int(m == b == "D" and scores.keys() == ids),
            "extra_top_ids": sum(scores[hit] == top for hit in extra),
        }
        totals.update(counts)
        rows.append(dict(marker_id=marker, mintx_status=m, busco_status=b, **counts))
    return dict(totals), rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", required=True, help="MinTx summary TSV[.gz]")
    parser.add_argument("--markers", required=True, help="MinTx marker TSV[.gz]")
    parser.add_argument("--busco", required=True, help="BUSCO full_table.tsv[.gz]")
    parser.add_argument(
        "--per-marker",
        action="store_true",
        help="Print per-marker rows instead of totals",
    )
    args = parser.parse_args()
    try:
        totals, rows = compare(args.summary, args.markers, args.busco)
    except (OSError, EOFError, ZlibError, ValueError, csv.Error) as error:
        parser.error(str(error))
    output = rows if args.per_marker else [totals]
    writer = csv.DictWriter(sys.stdout, output[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)


if __name__ == "__main__":
    main()
