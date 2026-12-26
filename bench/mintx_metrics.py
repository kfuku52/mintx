"""Read metric/value TSVs from MinTx runs."""

from __future__ import annotations

import csv
from pathlib import Path


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        columns = None
        report: dict[str, str] = {}
        for fields in reader:
            if not fields:
                continue
            if columns is None:
                if len(fields) != 2 or set(fields) in ({"metric", "value"}, {"key", "value"}):
                    columns = fields
                    continue
                columns = ["metric", "value"]

            item = dict(zip(columns, fields))
            key = item.get("metric") or item.get("key")
            value = item.get("value", "")
            # A positional fallback must not reuse the other named column.
            if not key and columns[0] != "value":
                key = fields[0]
            if not value and len(columns) > 1 and columns[1] not in ("metric", "key"):
                value = item.get(columns[1], "")
            if not key:
                continue
            if key in report:
                raise SystemExit(f"{path}:{reader.line_num}: duplicate metric {key!r}")
            report[key] = value
        return report
