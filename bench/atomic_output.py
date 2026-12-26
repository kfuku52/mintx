"""Stage output beside its destination for atomic replacement."""

from __future__ import annotations

import stat
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory


def _is_regular_file(path: Path, *, missing_ok: bool = False) -> bool:
    try:
        return stat.S_ISREG(path.lstat().st_mode)
    except FileNotFoundError:
        return missing_ok


def _check_destination(destination: Path) -> None:
    if not _is_regular_file(destination, missing_ok=True):
        raise SystemExit(f"expected a regular file: {destination}")


@contextmanager
def staged_output(destination: Path) -> Iterator[Path]:
    """Install the staged file only after writing and validation succeed."""
    _check_destination(destination)
    with TemporaryDirectory(dir=destination.parent) as directory:
        # Let the writer create the file with its usual umask-derived permissions.
        staged = Path(directory) / "output"
        yield staged
        if not _is_regular_file(staged):
            raise SystemExit(f"expected a regular staged file for {destination}: {staged}")
        _check_destination(destination)
        staged.replace(destination)
