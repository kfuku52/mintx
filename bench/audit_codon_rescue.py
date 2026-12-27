"""Audit MinTx v4 default calls against --no-codon-rescue on one fixed FASTA.

Run MinTx twice with identical inputs and settings except for that flag.
For --set representatives, use the same fixed subset in both runs and its
FASTA here. Never compare separate rerankings. Matching transcript counts
and hit IDs cannot verify sequence identity. All inputs may end in .gz.

The summary TSV counts markers. C includes single (S) and duplicated (D).
dependent_C counts default C versus ORF fragmented (F) or missing (M).
D_added and D_lost count D in only the default or only the ORF run,
respectively. A D gain can also be a C gain. Losing an ORF C in the
default run is an error. shared_complete_markers counts markers with at
least one shared transcript ID supporting C in both MinTx runs.

With --busco, split dependent_C by BUSCO C/F/M and count each D change
called D by BUSCO. --per-marker shows statuses, the number of shared
complete IDs and 0/1 change indicators in marker ID order.
"""

import argparse
import csv
import re
import sys
from collections import Counter
from datetime import date
from zlib import error as ZlibError

if __package__:
    from . import compare_completeness as reports
else:
    import compare_completeness as reports

DEFAULT_ESTIMATOR = "mintx-completeness-v4-estimate"
ORF_ESTIMATOR = "mintx-completeness-v4-orf-estimate"


def checked_summary(path, selection, estimator, fasta_count):
    row = reports.read_summary(path, selection)
    if row["estimator"] != estimator:
        raise ValueError(f"{path}: expected estimator {estimator}")
    # Mirror completeness_profile::valid_name and GeneticCode::from_str.
    for key, pattern in (
        ("lineage", r"[A-Za-z0-9][A-Za-z0-9_-]{0,119}_odb12(?:\.2)?"),
        ("creation_date", r"\d{4}-\d\d-\d\d"),
        ("source_sha256", r"[0-9a-fA-F]{64}"),
        ("genetic_code", r"[1-6]|9|1[0-6]|2[1-9]|3[0-3]"),
        ("mintx_version", r"\d+\.\d+\.\d+(?:-[\w.-]+)?(?:\+[\w.-]+)?"),
        ("transcripts", r"[1-9][0-9]*"),
    ):
        if not re.fullmatch(pattern, row.get(key, "")):
            raise ValueError(f"{path}: missing or invalid {key}")
    try:
        date.fromisoformat(row["creation_date"])
    except ValueError as error:
        raise ValueError(f"{path}: invalid creation_date") from error
    if int(row["transcripts"]) != fasta_count:
        raise ValueError(
            f"{path}: {row['transcripts']} transcripts for {selection}, "
            f"found {fasta_count} FASTA records"
        )
    return row


def audit(
    summary, markers, orf_summary, orf_markers, fasta, selection="full", busco=None
):
    ids = reports.read_fasta_ids(fasta)
    default = checked_summary(summary, selection, DEFAULT_ESTIMATOR, len(ids))
    orf = checked_summary(orf_summary, selection, ORF_ESTIMATOR, len(ids))
    common = {k: default[k] for k in reports.METADATA if k != "estimator"}
    reports.check_metadata(common, orf, orf_summary)

    calls = reports.read_markers(markers, default, ids)
    orf_calls = reports.read_markers(orf_markers, orf, ids)
    if calls.keys() != orf_calls.keys():
        raise ValueError("default and ORF marker sets differ")
    official = None
    if busco is not None:
        official = reports.read_busco(busco, default, ids)
        if calls.keys() != official.keys():
            raise ValueError("MinTx and BUSCO marker sets differ")

    # read_markers has reconciled each set of calls with its summary.
    totals = Counter(
        n=len(calls),
        default_C=int(default["C"]),
        orf_C=int(orf["C"]),
        default_D=int(default["D"]),
        orf_D=int(orf["D"]),
    )
    rows = []
    for marker in sorted(calls):
        d, hits = calls[marker]
        o, orf_hits = orf_calls[marker]
        if o in "SD" and d in "FM":
            raise ValueError(f"{marker}: reverse C loss (ORF {o}, default {d})")
        shared = len(hits.keys() & orf_hits.keys())
        changes = dict(
            dependent_C=int(d in "SD" and o in "FM"),
            D_added=int(d == "D" and o != "D"),
            D_lost=int(o == "D" and d != "D"),
        )
        totals.update(changes)
        totals["shared_complete_markers"] += bool(shared)
        row = dict(marker_id=marker, default=d, orf=o)
        if official is not None:
            b = official[marker][0]
            row["BUSCO"] = b
            totals.update(
                dependent_C_BUSCO_C=changes["dependent_C"] and b in "SD",
                dependent_C_BUSCO_F=changes["dependent_C"] and b == "F",
                dependent_C_BUSCO_M=changes["dependent_C"] and b == "M",
                D_added_BUSCO_D=changes["D_added"] and b == "D",
                D_lost_BUSCO_D=changes["D_lost"] and b == "D",
            )
        row.update(shared_ids=shared, **changes)
        rows.append(row)
    return dict(totals), rows


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--summary", required=True, help=f"{DEFAULT_ESTIMATOR} summary TSV"
    )
    parser.add_argument("--markers", required=True, help="default v4 marker TSV")
    parser.add_argument(
        "--orf-summary", required=True, help=f"{ORF_ESTIMATOR} summary TSV"
    )
    parser.add_argument(
        "--orf-markers", required=True, help="--no-codon-rescue marker TSV"
    )
    parser.add_argument("--fasta", required=True, help="FASTA for the selected set")
    parser.add_argument(
        "--set",
        dest="selection",
        choices=reports.SELECTIONS,
        default="full",
        help="MinTx set to audit (default %(default)s)",
    )
    parser.add_argument(
        "--busco", help="official BUSCO 6 transcriptome full_table.tsv for this FASTA"
    )
    parser.add_argument(
        "--per-marker", action="store_true", help="print one row per marker"
    )
    args = vars(parser.parse_args())
    per_marker = args.pop("per_marker")
    try:
        totals, rows = audit(**args)
    except (OSError, EOFError, ZlibError, ValueError, csv.Error) as error:
        parser.exit(1, f"{parser.prog}: error: {error}\n")
    output = rows if per_marker else [totals]
    writer = csv.DictWriter(sys.stdout, output[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(output)


if __name__ == "__main__":
    main()
