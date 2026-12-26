"""Shared file handling for MinTx run comparisons and summaries."""

from __future__ import annotations

import csv
from collections.abc import Iterable
from pathlib import Path


def expand_pattern(pattern: str, seed: str) -> Path:
    try:
        expanded = pattern.format(seed=seed)
    except KeyError as exc:
        raise SystemExit(f"unknown format key in pattern: {exc}") from exc
    except (AttributeError, IndexError, TypeError, ValueError) as exc:
        raise SystemExit(
            f"invalid pattern {pattern!r}. Use {{seed}} for the seed string and double literal braces."
        ) from exc
    return Path(expanded)


def output_conflict(
    out: Path | None, inputs: Iterable[Path], *, output_flag: str = "--out"
) -> str | None:
    if out is None:
        return None
    resolved = out.resolve()
    out_exists = resolved.exists()
    for source in inputs:
        # Resolve even missing inputs, then check existing files for hard links.
        if resolved == source.resolve() or (out_exists and source.exists() and resolved.samefile(source)):
            return f"{output_flag} {out} conflicts with input file {source}"
    return None


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.is_file():
        return {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        columns = None
        report: dict[str, str] = {}
        for fields in reader:
            if not fields:
                continue
            if columns is None:
                is_header = len(fields) != 2 or set(fields) in ({"metric", "value"}, {"key", "value"})
                columns = fields if is_header else ["metric", "value"]
                has_named_pair = "value" in columns and ("metric" in columns or "key" in columns)
                if is_header:
                    continue

            item = dict(zip(columns, fields))
            key = item.get("metric") or item.get("key")
            value = item.get("value", "")
            # Use legacy positions only when the named pair is absent or entirely empty.
            if not has_named_pair or not (key or value):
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
