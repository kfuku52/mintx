"""Stage output beside its destination for atomic replacement."""

from __future__ import annotations

import os
import shutil
import stat
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from tempfile import mkdtemp


def _lstat(path: Path) -> os.stat_result | None:
    try:
        return path.lstat()
    except FileNotFoundError:
        return None


def _file_version(info: os.stat_result | None) -> tuple[int, ...] | None:
    if info is None:
        return None
    # Tuple comparison of stat_result loses subsecond changes. Ignore atime
    # because reading the old output can update it.
    return (
        info.st_dev,
        info.st_ino,
        info.st_mode,
        info.st_nlink,
        info.st_uid,
        info.st_gid,
        info.st_size,
        info.st_mtime_ns,
        info.st_ctime_ns,
    )


@contextmanager
def staged_output(destination: Path) -> Iterator[Path]:
    """Install a completed file atomically, rejecting detectable conflicts.

    On POSIX, a replacement keeps only the ordinary permission bits (0o777)
    common to the staged file and the original. Narrowing permissions requires
    a singly linked stage that can be opened for reading or writing. Special
    bits are not copied from the original, and its owner, group and ACLs are
    not preserved. New files retain the writer's mode, including its umask.

    Creation uses a hard link so a concurrent creator cannot be overwritten.
    For existing files there is no portable conditional replace. These checks
    are lock-free and best effort. Unchanged metadata, reused inode numbers,
    or races between checks and chmod, installation or cleanup can hide changes.
    Moved or unverifiable staging directories are left in place.
    """
    # Keep the caller's traversal (including symlink/..) for the parent check.
    # Use the resolved directory for staging, installation and cleanup.
    if not destination.is_absolute():
        destination = Path.cwd() / destination
    parent = destination.parent.resolve(strict=True)
    parent_info = parent.stat()
    target = parent / destination.name
    original = _lstat(target)
    if original is not None and not stat.S_ISREG(original.st_mode):
        raise SystemExit(f"expected a regular file: {destination}")
    before = _file_version(original)

    # TemporaryDirectory's finalizer could delete a replacement by name.
    directory = Path(mkdtemp(dir=parent))
    staged = directory / "output"

    def staging_identity() -> tuple[int, int] | None:
        try:
            if not os.path.samestat(parent_info, parent.lstat()):
                return None
            info = directory.lstat()
        except OSError:
            return None
        if not stat.S_ISDIR(info.st_mode):
            return None
        return info.st_dev, info.st_ino

    unverifiable = f"cannot verify staging directory for {destination}: {directory}"
    identity = staging_identity()
    if identity is None:
        raise SystemExit(unverifiable)

    def staged_info() -> os.stat_result:
        if staging_identity() != identity:
            raise SystemExit(unverifiable)
        written = _lstat(staged)
        if written is None or not stat.S_ISREG(written.st_mode):
            raise SystemExit(f"expected a regular staged file for {destination}: {staged}")
        return written

    def restrict_mode(written: os.stat_result, mode: int) -> None:
        unsafe = f"cannot verify private staged file for {destination}: {staged}"
        if written.st_nlink != 1:
            raise SystemExit(unsafe)
        # A name swap must neither follow a symlink nor block on a FIFO.
        access = os.O_RDONLY if written.st_mode & stat.S_IRUSR else os.O_WRONLY
        fd = os.open(staged, access | os.O_NOFOLLOW | os.O_NONBLOCK)
        try:
            # Check the name and descriptor against the same single-link file,
            # including its mode, so a stricter intervening chmod cannot be undone.
            version = _file_version(written)
            if (
                _file_version(staged_info()) != version
                or _file_version(os.fstat(fd)) != version
            ):
                raise SystemExit(unsafe)
            os.fchmod(fd, mode)
        finally:
            os.close(fd)

        current = staged_info()
        if (
            not os.path.samestat(written, current)
            or current.st_nlink != 1
            or current.st_mode & 0o777 != mode
        ):
            raise SystemExit(unsafe)

    installed = False
    try:
        # Let the writer create the file with its usual umask-derived permissions.
        yield staged
        written = staged_info()
        if os.name == "posix" and original is not None:
            mode = written.st_mode & 0o777
            allowed = mode & original.st_mode
            if allowed != mode:
                restrict_mode(written, allowed)

        try:
            current_parent = destination.parent.stat()
        except OSError as error:
            raise SystemExit(f"cannot verify parent of {destination}: {error}") from error
        if not os.path.samestat(parent_info, current_parent):
            raise SystemExit(f"destination parent changed: {destination}")

        conflict = f"destination changed while staging: {destination}"
        if _file_version(_lstat(target)) != before:
            raise SystemExit(conflict)
        if original is None:
            # link fails atomically if another writer wins after the check.
            try:
                os.link(staged, target, follow_symlinks=False)
            except FileExistsError as error:
                raise SystemExit(conflict) from error
        else:
            staged.replace(target)
        installed = True
    finally:
        if staging_identity() == identity:
            # A cleanup failure must not mask the original exception.
            shutil.rmtree(directory, ignore_errors=not installed)
