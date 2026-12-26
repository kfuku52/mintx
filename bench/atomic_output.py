"""Stage output beside its destination for atomic replacement."""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory


@contextmanager
def staged_output(destination: Path) -> Iterator[Path]:
    """Install the staged file only after writing and validation succeed."""
    with TemporaryDirectory(dir=destination.parent) as directory:
        # Let the writer create the file with its usual umask-derived permissions.
        staged = Path(directory) / "output"
        yield staged
        staged.replace(destination)
