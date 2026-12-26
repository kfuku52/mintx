"""Shared file handling for MinTx run comparisons and summaries."""

from __future__ import annotations

import csv
import stat
from collections.abc import Iterable, Iterator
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
    # On Python 3.11, resolve() raises RuntimeError for symlink loops.
    try:
        resolved = out.resolve()
        out_exists = resolved.exists()
    except (OSError, RuntimeError) as exc:
        return f"{output_flag} {out}: {exc}"
    for source in inputs:
        # Resolve even missing inputs, then check existing files for hard links.
        try:
            if resolved == source.resolve() or (
                out_exists and source.exists() and resolved.samefile(source)
            ):
                return f"{output_flag} {out} conflicts with input file {source}"
        except (OSError, RuntimeError) as exc:
            return f"{source}: {exc}"
    return None


def read_wide_tsv(source: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a header and complete rows before any filtering or aggregation."""
    path = Path(source)
    try:
        if not stat.S_ISREG(path.stat().st_mode):
            raise SystemExit(f"{source}: not a regular file")
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t", strict=True)
            headers = next(reader, [])
            if not headers:
                raise SystemExit(f"{source}: missing TSV header")
            seen: set[str] = set()
            for index, name in enumerate(headers, 1):
                if not name.strip():
                    raise SystemExit(f"{source}: blank header in column {index}")
                if name in seen:
                    raise SystemExit(f"{source}: duplicate header {name!r}")
                seen.add(name)

            rows = []
            for cells in reader:
                # A blank line yields [] and a quoted empty cell yields [""].
                if not cells:
                    continue
                if len(cells) != len(headers):
                    raise SystemExit(
                        f"{source}: line {reader.line_num}: expected {len(headers)} "
                        f"columns, got {len(cells)}"
                    )
                rows.append(dict(zip(headers, cells)))
            return headers, rows
    except OSError as exc:
        raise SystemExit(f"{source}: {exc.strerror or exc}") from exc
    except UnicodeDecodeError as exc:
        raise SystemExit(f"{source}: invalid UTF-8: {exc}") from exc
    except csv.Error as exc:
        raise SystemExit(f"{source}: line {reader.line_num}: invalid TSV: {exc}") from exc


def _metric_rows(path: Path) -> Iterator[tuple[int, list[str]]]:
    try:
        if not path.is_file():
            return
        with path.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            for fields in reader:
                if fields:
                    yield reader.line_num, fields
    except UnicodeDecodeError as exc:
        raise SystemExit(f"{path}: invalid UTF-8: {exc}") from exc
    except csv.Error as exc:
        raise SystemExit(f"{path}:{reader.line_num}: invalid TSV: {exc}") from exc
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror}") from exc


def read_metric_tsv(path: Path) -> dict[str, str]:
    columns = None
    fallback_error = None
    report: dict[str, str] = {}
    for line, fields in _metric_rows(path):
        if columns is None:
            is_header = len(fields) != 2 or set(fields) in ({"metric", "value"}, {"key", "value"})
            columns = fields if is_header else ["metric", "value"]
            has_named_pair = "value" in columns and ("metric" in columns or "key" in columns)
            if is_header:
                for name in ("metric", "key", "value"):
                    if columns.count(name) > 1:
                        raise SystemExit(f"{path}:{line}: duplicate header {name!r}")
                # Legacy keys use fields[0] directly. A repeated second column
                # can shadow a legacy value, but may just be unused metadata.
                if len(columns) > 1 and columns.count(columns[1]) > 1:
                    fallback_error = f"{path}:{line}: duplicate header {columns[1]!r}"
                    if "value" not in columns:
                        raise SystemExit(fallback_error)
                continue

        item = dict(zip(columns, fields))
        key = item.get("metric") or item.get("key")
        value = item.get("value", "")
        # Use legacy positions only when the named pair is absent or entirely empty.
        if not has_named_pair or not (key or value):
            if not key and columns[0] != "value":
                key = fields[0]
            if key and not value and len(columns) > 1 and columns[1] not in ("metric", "key"):
                if fallback_error:
                    raise SystemExit(fallback_error)
                value = item.get(columns[1], "")
        if not key:
            continue
        if key in report:
            raise SystemExit(f"{path}:{line}: duplicate metric {key!r}")
        report[key] = value
    return report
