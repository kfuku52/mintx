"""Shared formatting and file handling for MinTx run comparisons and summaries."""

from __future__ import annotations

import argparse
import csv
import errno
import math
import os
import re
import shlex
import shutil
import stat
import sys
import tempfile
from collections.abc import Collection, Iterable, Iterator
from contextlib import ExitStack, suppress
from itertools import chain
from pathlib import Path
from typing import NoReturn, Optional, TextIO


def markdown_cell(text: str) -> str:
    text = re.sub(r"\r\n?|\n", "<br>", text)
    # Double only the backslashes before a pipe, then escape the pipe itself.
    return re.sub(r"(?<!\\)(\\*)\|", r"\1\1\\|", text)


def finite_ratio(numerator: float, denominator: float) -> float:
    """Return NaN for invalid ratios so report formatters leave the cell blank."""
    if denominator == 0 or not math.isfinite(denominator) or not math.isfinite(numerator):
        return math.nan
    ratio = numerator / denominator
    return ratio if math.isfinite(ratio) else math.nan


def format_threshold(value: float) -> str:
    """Keep the compact display format only if it round-trips the finite threshold."""
    value = float(value)
    if value.is_integer():
        return str(int(value))
    compact = f"{value:.12g}"
    return compact if float(compact) == value else repr(value)


def _metric_key(value: str) -> str:
    if value == "":
        raise argparse.ArgumentTypeError("metric name must not be empty")
    return value


def _group_by_column(value: str) -> str:
    if "=" in value:
        raise argparse.ArgumentTypeError(f"column name {value!r} cannot contain '='")
    return value


def summary_filter_hint(group_by: list[str], key: tuple[str, ...]) -> str:
    args = []
    for column, value in zip(group_by, key):
        args.extend(("--variant-delta-summary-filter", f"{column}={value}"))
    return shlex.join(args)


def resolve_source_metric_column(
    metric: str,
    source: str,
    headers_by_path: dict[Path, list[str]],
    *,
    missing_message: str | None = None,
) -> str:
    """Resolve an eval or report key per file as in wide-summary replay."""
    qualified = metric.startswith(f"{source}_")
    preferred = metric if qualified else f"{source}_{metric}"
    columns: dict[Path, str] = {}
    missing = []
    for path, headers in headers_by_path.items():
        if preferred in headers:
            columns[path] = preferred
        elif metric in headers:
            columns[path] = metric
        else:
            missing.append(path)

    if missing:
        if missing_message is None:
            names = metric if qualified else f"{metric}, {preferred}"
            missing_message = f"{source} metric column not found in every summary: {names}"
        raise SystemExit(f"{', '.join(map(str, missing))}: {missing_message}")
    if len(set(columns.values())) > 1:
        details = ", ".join(f"{path}: {name}" for path, name in columns.items())
        raise SystemExit(
            f"inconsistent {source} metric column for {metric!r} across summaries: {details}"
        )
    return next(iter(columns.values()), metric)


class _RunPattern(argparse.Action):
    """Reject empty arguments before repeated options or summary mode can hide them."""

    def __call__(
        self,
        parser: argparse.ArgumentParser,
        namespace: argparse.Namespace,
        values: str,
        option_string: str | None = None,
    ) -> None:
        if values == "":
            parser.exit(2, f"{parser.prog}: error: argument {option_string}: pattern must not be empty\n")
        setattr(namespace, self.dest, values)


def expand_pattern(pattern: str, seed: str) -> Path:
    try:
        expanded = pattern.format(seed=seed)
    except KeyError as exc:
        raise SystemExit(f"unknown format key in pattern: {exc}") from exc
    except (AttributeError, IndexError, TypeError, ValueError) as exc:
        raise SystemExit(
            f"invalid pattern {pattern!r}. Use {{seed}} for the seed string and double literal braces."
        ) from exc
    if expanded == "":
        raise SystemExit(f"invalid pattern {pattern!r}: expands to an empty path for seed {seed!r}")
    return Path(expanded)


def _file_path_string(value: str) -> str:
    """Validate a file argument while preserving its spelling for provenance."""
    # Path would silently turn "report/" or "report/." into "report".
    if os.path.basename(value) in ("", ".", "..") or "\0" in value:
        raise argparse.ArgumentTypeError(f"expected a file path, got {value!r}")
    return value


def _file_path(value: str) -> Path:
    return Path(_file_path_string(value))


def _check_stdout(stream: TextIO | None) -> None:
    # Python can start with sys.stdout set to None, which print silently ignores.
    if stream is None:
        raise SystemExit("stdout: unavailable")
    if getattr(stream, "closed", False):
        raise SystemExit("stdout: closed")


def _stdout_failure(stream: TextIO, exc: OSError) -> NoReturn:
    # A failed flush can leave buffered bytes for Python to retry at shutdown
    # (exit 120). Close only the interpreter's own failed stdout wrapper.
    if stream is sys.__stdout__:
        with suppress(OSError):
            stream.close()
    raise SystemExit(f"stdout: {exc.strerror or exc}") from None


def print_report_stdout(text: str) -> None:
    stream = sys.stdout
    _check_stdout(stream)
    try:
        print(text, file=stream, flush=True)
    except OSError as exc:
        _stdout_failure(stream, exc)


def print_output_path(path: Path) -> None:
    """Announce a completed report, honoring stdout's configured error policy first."""
    text = str(path)
    try:
        print_report_stdout(text)
    except UnicodeEncodeError:
        encoding = sys.stdout.encoding
        print_report_stdout(text.encode(encoding, "backslashreplace").decode(encoding))


ReportDestination = tuple[Path, Optional[tuple[int, ...]]]
OutputSnapshots = dict[tuple[str, Path], ReportDestination]


def _report_file_state(info: os.stat_result) -> tuple[int, ...]:
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def _stat_if_present(path: Path) -> os.stat_result | None:
    try:
        return path.stat()
    except (FileNotFoundError, NotADirectoryError):
        return None


def output_conflict(
    out: Path | None,
    inputs: Iterable[Path],
    *,
    output_flag: str = "--out",
    protect_missing: bool = False,
) -> str | None:
    _, conflict = preflight_report(out, inputs, output_flag=output_flag, protect_missing=protect_missing)
    return conflict


def preflight_report(
    out: Path | None,
    inputs: Iterable[Path],
    *,
    output_flag: str = "--out",
    protect_missing: bool = False,
) -> tuple[ReportDestination | None, str | None]:
    """Snapshot --out before checking inputs once. Return the snapshot and any conflict.

    Pass the snapshot to write_report_tsv after reading the inputs. Defer output
    validation so a dangling link to a missing input still reports the conflict.
    """
    if out is None:
        return None, None
    key = output_flag, out
    destinations, conflict = _preflight_reports([key], inputs, protect_missing=protect_missing)
    return destinations.get(key), conflict


def _preflight_reports(
    outputs: list[tuple[str, Path]], inputs: Iterable[Path], *, protect_missing: bool = False
) -> tuple[OutputSnapshots, str | None]:
    """Snapshot all outputs first, then check inputs once in output priority order."""
    destinations = {}
    active = []
    pending = None
    for flag, out in outputs:
        try:
            resolved = out.resolve()
            info = _stat_if_present(resolved)
        except (OSError, RuntimeError) as exc:
            # A conflict with an earlier output still takes precedence.
            pending = f"{flag} {out}: {exc}"
            break
        destinations[flag, out] = (resolved, _report_file_state(info) if info is not None else None)
        active.append((flag, out, resolved, info))
    if not active:
        return {}, pending

    required = {}
    for source in inputs:
        try:
            # A missing component before ".." can hide an existing hard link.
            target = source.resolve()
        except (OSError, RuntimeError) as exc:
            return {}, f"{source}: {exc}"

        source_info = None
        source_checked = False
        for index, (flag, out, resolved, info) in enumerate(active):
            context: Path | str = source
            conflict = resolved == target
            try:
                if not conflict and info is not None:
                    if not source_checked:
                        source_info = _stat_if_present(target)
                        source_checked = True
                    conflict = source_info is not None and os.path.samestat(info, source_info)
                # Even an existing output can require mkdir before a ".." component.
                may_create = protect_missing and (info is None or ".." in out.parts)
                if may_create and not conflict and not source.exists():
                    # Neither file may occupy a directory needed by the other.
                    context = f"{flag} {out} checking input file {source}"
                    if out not in required:
                        required[out] = _required_paths(out, resolved)
                    conflict = _matches_required_path(target, required[out])
                    if not conflict and info is None:
                        conflict = _matches_required_path(resolved, _required_paths(source, target))
                if not conflict:
                    continue
                pending = f"{flag} {out} conflicts with input file {source}"
            except (OSError, RuntimeError) as exc:
                pending = f"{context}: {exc}"

            # Only conflicts with earlier outputs can take precedence now.
            if index == 0:
                return {}, pending
            active = active[:index]
            break

    return ({} if pending else destinations), pending


def same_output_path(left: Path, right: Path) -> bool:
    if left == right:
        return True
    if len(left.parts) != len(right.parts):
        return False

    # Compare existing prefixes by inode. For missing components, only case
    # or Unicode differences need a lookup on the destination filesystem.
    ambiguous = []
    while not left.exists() and not right.exists():
        a, b = left.name, right.name
        if a != b:
            if a.isascii() and b.isascii() and a.lower() != b.lower():
                return False
            ambiguous.append((a, b))
        left, right = left.parent, right.parent

    if not (left.exists() and right.exists() and left.samefile(right)):
        return False
    if ambiguous and not left.is_dir():
        return False
    for a, b in ambiguous:
        with tempfile.TemporaryDirectory(dir=left) as tmp:
            (Path(tmp) / a).touch(exist_ok=False)
            if not (Path(tmp) / b).exists():
                return False
    return True


def _required_paths(output: Path, target: Path) -> set[Path]:
    required = {target, *target.parents}
    # mkdir still needs "new" in "new/../report", even though resolve drops it.
    if ".." in output.parts:
        required.update(parent.resolve() for parent in output.parents)
    return required


def _matches_required_path(candidate: Path, required: set[Path]) -> bool:
    return any(same_output_path(candidate, path) for path in required)


def output_needs_path(output: Path, other: Path) -> bool:
    target = output.resolve()
    candidate = other.resolve()
    return _matches_required_path(candidate, _required_paths(output, target))


def check_output_path(flag: str, path: Path) -> None:
    # mkdir can create missing parents, but cannot replace a dangling link.
    for parent in path.parents:
        if parent.is_dir():
            break
        # A missing component before ".." can hide an existing file or link.
        if ".." in parent.parts:
            parent = parent.parent.resolve() / parent.name
        if (parent.exists() or parent.is_symlink()) and not parent.is_dir():
            raise SystemExit(f"{flag} {path}: {parent} is not a directory")

    target = path.resolve()
    if path.is_symlink() and not target.parent.is_dir():
        raise SystemExit(f"{flag} {path}: {target.parent} is not a directory")
    # stat the supplied path to catch invalid components inside symlinks.
    # Creating missing parents can also make a path through ".." reachable.
    for destination in (path, target):
        try:
            mode = destination.stat().st_mode
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(mode):
            raise SystemExit(f"{flag} {path} is not a regular file")
        break


def preflight_outputs(
    first: tuple[str, Path],
    second: tuple[str, Path | None],
    inputs: Collection[Path],
) -> OutputSnapshots:
    """Check for conflicts and snapshot each destination for write_prepared_outputs."""
    first_flag, out = first
    second_flag, other = second
    outputs = [first]
    if other is not None:
        outputs.append((second_flag, other))

    destinations, conflict = _preflight_reports(outputs, inputs)
    if conflict:
        raise SystemExit(conflict)

    try:
        # A changed path can itself look like an alias of the other report.
        # Check it before comparing outputs, but defer file-type validation.
        for flag, path in outputs:
            current, conflict = preflight_report(path, (), output_flag=flag)
            if conflict:
                raise SystemExit(conflict)
            if current != destinations[flag, path]:
                raise SystemExit(f"{flag} {path}: destination changed while checking inputs")

        if other is not None and (
            output_conflict(other, [out])
            or output_needs_path(other, out)
            or output_needs_path(out, other)
        ):
            raise SystemExit(f"{second_flag} {other} conflicts with {first_flag} {out}")

        for flag, path in outputs:
            check_output_path(flag, path)
        return destinations
    except (OSError, RuntimeError) as exc:
        reason = exc.strerror if isinstance(exc, OSError) else str(exc)
        raise SystemExit(f"{flag} {path}: {reason}") from None


def _remove_empty_output(path: Path, created: tuple[int, ...]) -> None:
    try:
        entry = path.lstat()
        if entry.st_size == 0 and _report_file_state(entry) == created:
            path.unlink()
    except OSError:
        # Preserve the open error if the entry disappeared or cleanup failed.
        pass


def write_prepared_outputs(
    *prepared: tuple[str, Path, bytes], preflight: OutputSnapshots | None = None
) -> None:
    """Open and recheck all outputs before truncating any.

    This is best effort. Changes preserving the resolved path and file metadata
    can go undetected. Neither cleanup nor writes are atomic with their checks.
    """
    try:
        destinations = []
        for flag, path, _ in prepared:
            destination = _report_destination(path, flag)
            if preflight is not None and destination != preflight.get((flag, path)):
                raise SystemExit(f"{flag} {path}: destination changed while rendering reports")
            destinations.append(destination)
        for flag, path, _ in prepared:
            path.parent.mkdir(parents=True, exist_ok=True)

        # Keep descriptors open during cleanup so their inodes cannot be reused.
        with ExitStack() as files, ExitStack() as cleanup:
            opened = []
            for (flag, path, data), destination in zip(prepared, destinations):
                changed = f"{flag} {path}: destination changed while opening reports"
                if _report_destination(path, flag) != destination:
                    raise SystemExit(changed)
                fd = _open_report(path, destination, changed, files, cleanup)
                handle = files.enter_context(os.fdopen(fd, "wb", closefd=False))
                opened.append((flag, path, handle, data))

            # A new hard link can also change the first file's ctime.
            # Report the alias before checking for edits to either file.
            seen = {}
            for flag, path, handle, _ in opened:
                info = os.fstat(handle.fileno())
                if not stat.S_ISREG(info.st_mode):
                    raise SystemExit(f"{flag} {path} is not a regular file")
                identity = info.st_dev, info.st_ino
                if identity in seen:
                    raise SystemExit(f"{flag} {path} conflicts with {seen[identity]}")
                seen[identity] = f"{flag} {path}"

            for (flag, path, handle, _), (target, original) in zip(opened, destinations):
                if not _matches_report_destination(path, handle.fileno(), target, original):
                    raise SystemExit(f"{flag} {path}: destination changed while opening reports")

            cleanup.pop_all()
            for flag, path, handle, data in opened:
                handle.truncate(0)
                handle.write(data)
                handle.flush()
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
        raise SystemExit(f"{flag} {path}: {reason}") from None


class _LFRecordWriter:
    def __init__(self, stream: TextIO) -> None:
        self.stream = stream

    def write(self, record: str) -> int:
        # csv writes one complete record at a time. Preserve embedded CRLF.
        line = record.removesuffix("\r\n") + "\n"
        if self.stream is not sys.stdout:
            return self.stream.write(line)
        try:
            return self.stream.write(line)
        except OSError as exc:
            _stdout_failure(self.stream, exc)


def write_lf_tsv(stream: TextIO, fieldnames: list[str], rows: Iterable[dict[str, str]]) -> None:
    """Stream minimally quoted TSV with LF record separators."""
    encoding = None
    if stream is sys.stdout:
        _check_stdout(stream)
        encoding = getattr(stream, "encoding", None)

    # Both CLIs supply lists of string-valued rows. Check them before the header
    # without rendering TSV twice or consuming one-shot iterables.
    if encoding and isinstance(rows, list):
        errors = getattr(stream, "errors", None) or "strict"
        values = (value for row in rows for value in row.values())
        try:
            for value in chain(fieldnames, values):
                if isinstance(value, str) and (encoding != "utf-8" or not value.isascii()):
                    value.encode(encoding, errors)
        except UnicodeEncodeError:
            raise SystemExit(f"stdout: cannot encode TSV data as {encoding}") from None

    # Older csv writers only quote bare CR if it occurs in the line terminator.
    writer = csv.DictWriter(_LFRecordWriter(stream), fieldnames, delimiter="\t", lineterminator="\r\n")
    writer.writeheader()
    writer.writerows(rows)
    if stream is sys.stdout:
        try:
            stream.flush()
        except OSError as exc:
            _stdout_failure(stream, exc)


def _report_destination(path: Path, flag: str = "--out") -> ReportDestination:
    check_output_path(flag, path)
    # A missing parent in "new/../report" can hide an existing destination.
    target = path.resolve()
    try:
        return target, _report_file_state(target.stat())
    except FileNotFoundError:
        return target, None


def _matches_report_destination(
    path: Path, fd: int, target: Path, original: tuple[int, ...] | None
) -> bool:
    if path.resolve() != target:
        return False
    current = path.stat()
    opened = os.fstat(fd)
    if not os.path.samestat(current, opened):
        return False
    if original is None:
        return opened.st_size == 0
    return _report_file_state(opened) == original


def _open_report(
    path: Path, destination: ReportDestination, changed: str, files: ExitStack, cleanup: ExitStack
) -> int:
    """Keep the descriptor open until after any cleanup of a new file."""
    target, original = destination
    name = os.fspath(path)
    flags = os.O_WRONLY | getattr(os, "O_NONBLOCK", 0)
    if original is None:
        # O_EXCL rejects even a dangling symlink. Follow only leaf links,
        # keeping components such as "missing/.." for the OS to validate.
        seen = set()
        while os.path.islink(name):
            if name in seen:
                raise SystemExit(changed)
            seen.add(name)
            name = os.path.join(os.path.dirname(name), os.readlink(name))
        if Path(name).resolve() != target:
            raise SystemExit(changed)
        flags |= os.O_CREAT | os.O_EXCL

    # Open existing files without O_CREAT or O_TRUNC, including write-only files.
    fd = os.open(name, flags, 0o666)
    files.callback(os.close, fd)
    if original is None:
        cleanup.callback(_remove_empty_output, Path(name), _report_file_state(os.fstat(fd)))
    return fd


def _publish_report(
    path: Path, report: TextIO, target: Path, original: tuple[int, ...] | None
) -> None:
    changed = f"--out {path}: destination changed while rendering report"
    if _report_destination(path) != (target, original):
        raise SystemExit(changed)

    path.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as files, ExitStack() as cleanup:
        fd = _open_report(path, (target, original), changed, files, cleanup)
        handle = files.enter_context(os.fdopen(fd, "w", encoding="utf-8", newline="", closefd=False))
        if not _matches_report_destination(path, fd, target, original):
            raise SystemExit(changed)
        if original is not None:
            handle.truncate(0)
        cleanup.pop_all()
        shutil.copyfileobj(report, handle, length=64 * 1024)


def write_report_tsv(
    path: Path,
    fieldnames: list[str],
    rows: Iterable[dict[str, str]],
    *,
    lf_records: bool = False,
    preflight: ReportDestination | None = None,
) -> None:
    """Guard the destination from preflight (or entry) through rendering.

    This is best effort. Changes leaving the same resolved path and file metadata
    can go undetected, and the final descriptor check and in-place copy are not atomic.
    """
    try:
        current = _report_destination(path)
        if preflight is None:
            preflight = current
        elif current != preflight:
            raise SystemExit(f"--out {path}: destination changed while comparing inputs")
        with tempfile.SpooledTemporaryFile(
            mode="w+", encoding="utf-8", newline="", max_size=1024 * 1024
        ) as report:
            stream = _LFRecordWriter(report) if lf_records else report
            writer = csv.DictWriter(stream, delimiter="\t", fieldnames=fieldnames)
            writer.writeheader()
            for row in rows:
                try:
                    writer.writerow(row)
                except (AttributeError, TypeError) as exc:
                    raise SystemExit(f"--out {path}: invalid TSV row: {exc}") from None
            report.seek(0)

            _publish_report(path, report, *preflight)
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
        raise SystemExit(f"--out {path}: {reason}") from None


def _regular_input_opener(name: str, flags: int) -> int:
    # A FIFO substituted after stat must not block open before we can check the descriptor.
    fd = os.open(name, flags | getattr(os, "O_NONBLOCK", 0))
    try:
        if not stat.S_ISREG(os.fstat(fd).st_mode):
            raise OSError(errno.EINVAL, "not a regular file", name)
    except BaseException:
        os.close(fd)
        raise
    return fd


def read_wide_tsv(source: str | Path) -> tuple[list[str], list[dict[str, str]]]:
    """Read a header and complete rows before any filtering or aggregation."""
    path = Path(source)
    try:
        if not stat.S_ISREG(path.stat().st_mode):
            raise SystemExit(f"{source}: not a regular file")
        with open(path, encoding="utf-8-sig", newline="", opener=_regular_input_opener) as handle:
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


def optional_input_mode(path: Path) -> int | None:
    # A dangling link can cause ENOENT anywhere in the path. Find the
    # nearest existing entry and follow it before treating a file as absent.
    for entry in (path, *path.parents):
        try:
            mode = entry.lstat().st_mode
        except FileNotFoundError:
            continue
        if stat.S_ISLNK(mode):
            try:
                mode = entry.stat().st_mode
            except FileNotFoundError:
                raise SystemExit(f"{path}: broken symlink") from None
        return mode if entry == path else None
    return None


def _metric_rows(path: Path) -> Iterator[tuple[int, list[str]]]:
    try:
        mode = optional_input_mode(path)
        if mode is None:
            return
        if not stat.S_ISREG(mode):
            raise SystemExit(f"{path}: not a regular file")
        with open(path, encoding="utf-8-sig", newline="", opener=_regular_input_opener) as handle:
            reader = csv.reader(handle, delimiter="\t", strict=True)
            for fields in reader:
                if fields:
                    yield reader.line_num, fields
    except UnicodeDecodeError as exc:
        raise SystemExit(f"{path}: invalid UTF-8: {exc}") from exc
    except csv.Error as exc:
        raise SystemExit(f"{path}:{reader.line_num}: invalid TSV: {exc}") from exc
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from exc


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

        # Short rows can omit values, but zip would silently discard extra fields.
        if len(fields) > len(columns):
            raise SystemExit(f"{path}:{line}: expected {len(columns)} columns, got {len(fields)}")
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
