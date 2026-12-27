"""Compare MinTx calls with an official transcriptome BUSCO 6 table.

Missed means BUSCO only and extra means MinTx only. ID counts include only
complete (S/D) hits, once per transcript per marker. extra_top_ids counts
all extra IDs tied for the highest MinTx score on their marker. Run BUSCO on
the matching FASTA (the representative FASTA for --set representatives)
and verify that both reports used the same lineage release.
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

SELECTIONS = ("full", "representatives")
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

    def fields(line, line_num):
        # MinTx TSV is unquoted. Hit lists can exceed csv's field size limit.
        if "\0" in line:
            raise ValueError(f"{path}:{line_num}: NUL in TSV")
        line = line.rstrip("\r\n")
        return line.split("\t") if line else []

    with open_report(path) as stream:
        header = fields(next(stream, ""), 1)
        if len(header) != len(set(header)) or any(not k.strip() for k in header):
            raise ValueError(f"{path}: duplicate or empty column")
        for name in required.split():
            if name not in header:
                raise ValueError(f"{path}: missing {name} column")
        for line_num, line in enumerate(stream, 2):
            row = fields(line, line_num)
            if len(row) != len(header):
                raise ValueError(f"{path}:{line_num}: wrong number of fields")
            yield dict(zip(header, row))


def read_fasta_ids(path):
    """Keep the first token of each header, without storing the sequences."""
    ids = set()
    current = None
    has_sequence = False
    with open_report(path) as stream:
        for i, line in enumerate(stream, 1):
            if line.startswith(">"):
                if current is not None and not has_sequence:
                    raise ValueError(f"{path}: empty FASTA entry {current!r}")
                fields = line[1:].split(None, 1)
                if not fields:
                    raise ValueError(f"{path}:{i}: blank FASTA ID")
                current = fields[0]
                if current in ids:
                    raise ValueError(f"{path}:{i}: duplicate FASTA ID {current!r}")
                ids.add(current)
                has_sequence = False
            elif not line.isspace():
                if current is None:
                    raise ValueError(f"{path}:{i}: FASTA data before first header")
                has_sequence = True
    if current is None:
        raise ValueError(f"{path}: no FASTA records")
    if not has_sequence:
        raise ValueError(f"{path}: empty FASTA entry {current!r}")
    return ids


def check_metadata(reference, row, where):
    for key in METADATA:
        if (
            key in reference
            and key in row
            and (not row[key].strip() or row[key] != reference[key])
        ):
            raise ValueError(f"{where}: missing or mixed {key}")


def read_summary(path, selection="full"):
    if selection not in SELECTIONS:
        choices = " or ".join(SELECTIONS)
        raise ValueError(f"invalid selection {selection!r} (expected {choices})")
    rows = list(table(path, "set estimator lineage creation_date n C S D F M"))
    sets = [row["set"].strip() for row in rows]
    if selection not in sets:
        raise ValueError(f"{path}: missing {selection} set")
    if sets.count("full") != 1 or len(sets) > 2 or "" in sets:
        raise ValueError(f"{path}: expected one full set and at most one other set")
    selected = rows[sets.index(selection)]
    for row in rows:
        check_metadata(selected, row, path)
        if not all(row[k].isdecimal() for k in "nCSDFM"):
            raise ValueError(f"{path}: invalid counts for {row['set']}")
        n, c, s, d, f, m = (int(row[k]) for k in "nCSDFM")
        if not n or c != s + d or n != c + f + m:
            raise ValueError(f"{path}: inconsistent counts for {row['set']}")
    return selected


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


def read_markers(path, summary, fasta_ids=None):
    selection = summary["set"].strip()
    status_key = f"{selection}_status"
    ids_key = f"{selection}_hit_ids"
    score_key = f"{selection}_score"
    coverage_key = f"{selection}_coverage"
    calls = {}
    for row in table(path, f"marker_id {status_key} {ids_key} {score_key} estimator"):
        marker, status = row["marker_id"], row[status_key]
        where = f"{path}:{marker} ({selection})"
        if not re.fullmatch(r"\S+", marker) or marker in calls:
            raise ValueError(f"{where}: invalid or duplicate marker")
        check_metadata(summary, row, where)
        # Split before decoding, and decode %25 last so %253B stays literal %3B.
        ids = [
            s.replace("%3B", ";").replace("%25", "%")
            for s in annotations(row[ids_key])
        ]
        n = len(ids)
        valid = {"S": n == 1, "D": n >= 2, "F": n >= 1, "M": n == 0}
        if not valid.get(status):
            raise ValueError(f"{where}: invalid {status_key} {status!r} for {n} hits")
        if len(set(ids)) != n or any(not re.fullmatch(r"\S+", s) for s in ids):
            raise ValueError(f"{where}: invalid or duplicate hit IDs")
        if fasta_ids is not None:
            for hit in ids:
                if hit not in fasta_ids:
                    raise ValueError(f"{where}: MinTx hit ID {hit!r} not in FASTA")
        scores = [number(s, where) for s in annotations(row[score_key])]
        if len(scores) != n:
            raise ValueError(f"{where}: expected one score per hit")
        if coverage_key in row:
            coverage = annotations(row[coverage_key])
            if len(coverage) != n or any(number(c, where) > 1 for c in coverage):
                raise ValueError(f"{where}: invalid {coverage_key}")
        calls[marker] = status, dict(zip(ids, scores)) if status in "SD" else {}
    counts = Counter(status for status, _ in calls.values())
    if any(counts[k] != int(summary[k]) for k in "SDFM"):
        raise ValueError(f"{path}: {selection} status counts differ from summary")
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


def read_busco(path, summary, fasta_ids=None):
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
                if fasta_ids is not None and locus[0] not in fasta_ids:
                    raise ValueError(f"{where}: BUSCO hit ID {locus[0]!r} not in FASTA")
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


def compare(summary, markers, busco, selection="full", fasta=None):
    """Return aggregate counts and the contributing rows in marker ID order.

    If provided, check the BUSCO input FASTA against the selected transcript
    count and both reports' hit IDs, including fragments.
    """
    selected = read_summary(summary, selection)
    fasta_ids = None
    if fasta is not None:
        if not selected.get("transcripts", "").isdecimal():
            raise ValueError(
                f"{summary}: missing or invalid 'transcripts' field for {selection}"
            )
        expected = int(selected["transcripts"])
        try:
            fasta_ids = read_fasta_ids(fasta)
        except (gzip.BadGzipFile, EOFError, ZlibError, UnicodeDecodeError) as error:
            raise ValueError(f"{fasta}: cannot read FASTA: {error}") from error
        if len(fasta_ids) != expected:
            raise ValueError(
                f"{fasta}: {len(fasta_ids)} FASTA records, "
                f"expected {expected} transcripts for {selection}"
            )
    mintx = read_markers(markers, selected, fasta_ids)
    official = read_busco(busco, selected, fasta_ids)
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
        "--fasta",
        metavar="FILE[.gz]",
        help=(
            "FASTA supplied to BUSCO. Check its record count against the selected "
            "MinTx set's transcripts field and require all MinTx and BUSCO hit IDs "
            "(including fragments) to occur in it. IDs are the first whitespace-"
            "delimited words in the headers and are case-sensitive. Matching counts "
            "and IDs cannot verify sequences or distinguish all reused IDs."
        ),
    )
    parser.add_argument(
        "--set",
        dest="selection",
        choices=SELECTIONS,
        default="full",
        help="MinTx set to compare (defaults to %(default)s)",
    )
    parser.add_argument(
        "--per-marker",
        action="store_true",
        help="Print per-marker rows instead of totals",
    )
    args = parser.parse_args()
    try:
        totals, rows = compare(
            args.summary, args.markers, args.busco, args.selection, fasta=args.fasta
        )
    except (OSError, EOFError, ZlibError, ValueError, csv.Error) as error:
        parser.error(str(error))
    output = rows if args.per_marker else [totals]
    writer = csv.DictWriter(sys.stdout, output[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)


if __name__ == "__main__":
    main()
