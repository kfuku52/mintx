from __future__ import annotations

import gc
import os
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier
from unittest.mock import patch

from bench.atomic_output import staged_output


class StagedOutputTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.destination = self.root / "result"
        self.target = self.root / "target"
        self.target.write_bytes(b"keep")
        self.missing = self.root / "missing"
        self.invalid_entries = {
            "directory": Path.mkdir,
            "fifo": os.mkfifo,
            "link": lambda path: path.symlink_to(self.target),
            "dangling": lambda path: path.symlink_to(self.missing),
        }

    def test_regular_and_empty_files_are_installed_on_success(self) -> None:
        with staged_output(self.destination) as staged:
            self.assertFalse(staged.exists())
            self.assertEqual(staged.parent.stat().st_mode & 0o077, 0)
            staged.write_bytes(b"new")
            written = staged.stat()
            self.assertFalse(self.destination.exists())
        self.assertTrue(os.path.samestat(written, self.destination.stat()))
        self.assertEqual(self.destination.stat().st_mode, self.target.stat().st_mode)
        self.assertEqual(self.destination.stat().st_nlink, 1)
        with staged_output(self.destination) as staged:
            staged.write_bytes(b"")
            self.assertEqual(self.destination.read_bytes(), b"new")
            written = staged.stat()
        self.assertTrue(os.path.samestat(written, self.destination.stat()))
        self.assertEqual(self.destination.read_bytes(), b"")
        self.assertEqual(self.destination.stat().st_mode, self.target.stat().st_mode)
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

    @unittest.skipUnless(os.name == "posix", "POSIX file modes")
    def test_replacement_intersects_modes_without_changing_old_peer(self) -> None:
        for old, written, expected in (
            (0o600, 0o644, 0o600),
            (0o640, 0o644, 0o640),
            (0o1750, 0o674, 0o650),
        ):
            with self.subTest(old=oct(old), written=oct(written)):
                destination = self.root / f"result-{old:o}"
                os.link(self.target, destination)
                destination.chmod(old)
                with staged_output(destination) as staged:
                    staged.write_bytes(b"new")
                    staged.chmod(written)
                    inode = staged.stat()
                self.assertTrue(os.path.samestat(inode, destination.stat()))
                self.assertEqual(destination.stat().st_mode & 0o7777, expected)
                self.assertEqual(destination.read_bytes(), b"new")
                self.assertEqual(self.target.stat().st_mode & 0o7777, old)
                self.assertEqual(self.target.read_bytes(), b"keep")
                self.assertFalse(staged.parent.exists())

    @unittest.skipUnless(os.name == "posix", "POSIX file modes")
    def test_new_equal_and_stricter_modes_need_no_chmod(self) -> None:
        with patch.object(os, "fchmod") as chmod:
            for old in (None, 0o600, 0o644):
                with self.subTest(old=old):
                    if old is not None:
                        self.destination.chmod(old)
                    with staged_output(self.destination) as staged:
                        staged.write_bytes(b"new")
                        staged.chmod(0o600)
                    self.assertEqual(self.destination.stat().st_mode & 0o7777, 0o600)
            chmod.assert_not_called()

    @unittest.skipUnless(os.name == "posix", "POSIX file modes")
    def test_failed_restriction_closes_descriptor_and_preserves_original(self) -> None:
        self.destination.write_bytes(b"old")
        self.destination.chmod(0o600)
        before = self.destination.stat()
        with patch.object(os, "fchmod", side_effect=PermissionError("denied")) as chmod:
            with self.assertRaisesRegex(PermissionError, "denied"):
                with staged_output(self.destination) as staged:
                    staged.write_bytes(b"new")
                    staged.chmod(0o644)
        with self.assertRaises(OSError):
            os.fstat(chmod.call_args.args[0])
        self.assertEqual(self.destination.stat(), before)
        self.assertEqual(self.destination.read_bytes(), b"old")
        self.assertFalse(staged.parent.exists())

    @unittest.skipUnless(os.name == "posix", "POSIX file modes")
    def test_restriction_rejects_linked_or_mismatched_stage(self) -> None:
        self.destination.write_bytes(b"old")
        self.destination.chmod(0o600)
        self.target.chmod(0o644)
        real_open = os.open

        def open_file(path, flags, *args, **kwargs):
            if path == staged:
                self.assertTrue(flags & os.O_NOFOLLOW)
                self.assertTrue(flags & os.O_NONBLOCK)
                if kind == "different inode":
                    path = self.target
            return real_open(path, flags, *args, **kwargs)

        for kind in ("symlink", "hard link", "different inode"):
            with self.subTest(kind=kind), patch.object(os, "fchmod") as chmod:
                with self.assertRaises(SystemExit), patch.object(os, "open", open_file):
                    with staged_output(self.destination) as staged:
                        if kind == "symlink":
                            staged.symlink_to(self.target)
                        elif kind == "hard link":
                            os.link(self.target, staged)
                        else:
                            staged.write_bytes(b"new")
                            staged.chmod(0o644)
                chmod.assert_not_called()
                self.assertEqual(self.target.stat().st_mode & 0o777, 0o644)
                self.assertEqual(self.target.read_bytes(), b"keep")
                self.assertEqual(self.destination.read_bytes(), b"old")
                self.assertFalse(staged.parent.exists())

    def test_only_one_writer_can_create_a_missing_destination(self) -> None:
        writers = 8
        ready = Barrier(writers, timeout=10)

        def write(value: bytes) -> bytes | None:
            try:
                with staged_output(self.destination) as staged:
                    staged.write_bytes(value)
                    ready.wait()
            except SystemExit as error:
                self.assertIn(str(self.destination), str(error))
                return None
            return value

        with ThreadPoolExecutor(max_workers=writers) as pool:
            results = list(pool.map(write, (bytes([i]) for i in range(writers))))
        winners = [value for value in results if value is not None]
        self.assertEqual(winners, [self.destination.read_bytes()])
        self.assertEqual(self.destination.stat().st_nlink, 1)
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

        with staged_output(self.destination) as staged:
            staged.write_bytes(b"next")
        self.assertEqual(self.destination.read_bytes(), b"next")
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

    def test_late_creation_at_install_is_preserved(self) -> None:
        link = os.link

        def create_first(source, destination, **kwargs):
            self.destination.write_bytes(b"late")
            return link(source, destination, **kwargs)

        with patch.object(os, "link", side_effect=create_first):
            with self.assertRaises(SystemExit) as error:
                with staged_output(self.destination) as staged:
                    staged.write_bytes(b"new")
        self.assertIn(str(self.destination), str(error.exception))
        self.assertEqual(self.destination.read_bytes(), b"late")
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

    def test_link_error_does_not_fall_back_to_replacement(self) -> None:
        with patch.object(os, "link", side_effect=OSError("link failed")):
            with self.assertRaisesRegex(OSError, "link failed"):
                with staged_output(self.destination) as staged:
                    staged.write_bytes(b"new")
        self.assertEqual(list(self.root.iterdir()), [self.target])

    def test_changed_regular_destination_is_preserved(self) -> None:
        def edit(path: Path) -> None:
            before = path.stat()
            path.write_bytes(b"edit")
            # Same size and whole-second mtime as the original.
            os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns + 1))

        alias = self.root / "alias"
        timestamp = 1_600_000_000_000_000_000
        os.utime(self.target, ns=(timestamp, timestamp))
        changes = {
            "edit": (edit, b"edit"),
            "replacement": (self.target.replace, b"keep"),
            "permissions": (lambda path: path.chmod(0o600), b"orig"),
            "hard link": (lambda path: os.link(path, alias), b"orig"),
        }
        for name, (change, contents) in changes.items():
            with self.subTest(name=name):
                destination = self.root / name
                destination.write_bytes(b"orig")
                destination.chmod(0o644)
                os.utime(destination, ns=(timestamp, timestamp))
                with self.assertRaises(SystemExit) as error:
                    with staged_output(destination) as staged:
                        staged.write_bytes(b"new")
                        change(destination)
                        current = destination.stat()
                self.assertIn(str(destination), str(error.exception))
                self.assertFalse(staged.parent.exists())
                self.assertEqual(destination.stat(), current)
                self.assertEqual(destination.read_bytes(), contents)
        self.assertTrue(alias.samefile(self.root / "hard link"))

    def test_deleted_destination_is_not_recreated(self) -> None:
        self.destination.write_bytes(b"old")
        with self.assertRaises(SystemExit) as error:
            with staged_output(self.destination) as staged:
                staged.write_bytes(b"new")
                self.destination.unlink()
        self.assertIn(str(self.destination), str(error.exception))
        self.assertEqual(list(self.root.iterdir()), [self.target])

    def test_relative_symlink_dotdot_path_survives_cwd_change(self) -> None:
        parent = self.root / "parent"
        child = parent / "child"
        child.mkdir(parents=True)
        (self.root / "alias").symlink_to(child)
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(self.root)
        with staged_output(Path("alias/../result")) as staged:
            os.chdir(child)
            self.assertTrue(staged.parent.parent.samefile(parent))
            staged.write_bytes(b"new")
        self.assertEqual((parent / "result").read_bytes(), b"new")
        self.assertCountEqual(parent.iterdir(), [child, parent / "result"])
        self.assertFalse(self.destination.exists())
        self.assertEqual(list(child.iterdir()), [])

    def test_writer_failure_after_cwd_change_cleans_original_stage(self) -> None:
        other = self.root / "other"
        other.mkdir()
        self.addCleanup(os.chdir, Path.cwd())
        os.chdir(self.root)
        with self.assertRaisesRegex(OSError, "interrupted"):
            with staged_output(Path("result")) as staged:
                staged.write_bytes(b"partial")
                os.chdir(other)
                raise OSError("interrupted")
        self.assertCountEqual(self.root.iterdir(), [other, self.target])
        self.assertEqual(list(other.iterdir()), [])

    def test_redirected_parent_rejected_and_only_original_stage_cleaned(self) -> None:
        original = self.root / "original"
        other = self.root / "other"
        original.mkdir()
        other.mkdir()
        alias = self.root / "alias"
        alias.symlink_to(original)
        destination = alias / "result"
        destination.write_bytes(b"old")
        # Even the same file in both directories must not mask redirection.
        os.link(destination, other / "result")
        with self.assertRaises(SystemExit) as error:
            with staged_output(destination) as staged:
                decoy = other / staged.parent.name / staged.name
                decoy.parent.mkdir()
                decoy.write_bytes(b"keep")
                alias.unlink()
                alias.symlink_to(other)
                staged.write_bytes(b"new")
        self.assertIn(str(destination), str(error.exception))
        self.assertEqual(decoy.read_bytes(), b"keep")
        self.assertEqual((original / "result").read_bytes(), b"old")
        self.assertTrue(destination.samefile(original / "result"))
        self.assertEqual(list(original.iterdir()), [original / "result"])

    def test_removed_parent_symlink_discards_stage(self) -> None:
        alias = self.root / "alias"
        alias.symlink_to(self.root)
        destination = alias / "result"
        with self.assertRaises(SystemExit) as error:
            with staged_output(destination) as staged:
                staged.write_bytes(b"new")
                alias.unlink()
        self.assertIn(str(destination), str(error.exception))
        self.assertEqual(list(self.root.iterdir()), [self.target])

    def test_replaced_staging_directory_is_never_used_or_cleaned(self) -> None:
        for kind in ("directory", "symlink", "file", "missing"):
            for existing, failure in (
                (False, None),
                (True, None),
                (True, OSError("write failed")),
                (True, KeyboardInterrupt()),
            ):
                with self.subTest(kind=kind, existing=existing, failure=failure):
                    parent = Path(tempfile.mkdtemp(dir=self.root))
                    destination = parent / "result"
                    if existing:
                        destination.write_bytes(b"old")
                    moved = parent / "moved"
                    expected = SystemExit if failure is None else type(failure)
                    with self.assertRaises(expected) as error:
                        with staged_output(destination) as staged:
                            staged.write_bytes(b"original")
                            directory = staged.parent
                            directory.rename(moved)
                            if kind == "directory":
                                directory.mkdir()
                                staged.write_bytes(b"unrelated")
                                (directory / "notes").write_bytes(b"keep")
                            elif kind == "symlink":
                                # Following this link would find the original inode.
                                directory.symlink_to(moved)
                            elif kind == "file":
                                directory.write_bytes(b"keep")
                            if failure is not None:
                                raise failure

                    if failure is None:
                        self.assertIn(str(destination), str(error.exception))
                    else:
                        self.assertIs(error.exception, failure)
                    gc.collect()  # A delayed finalizer must not delete the replacement.
                    if existing:
                        self.assertEqual(destination.read_bytes(), b"old")
                    else:
                        self.assertFalse(os.path.lexists(destination))
                    self.assertEqual((moved / staged.name).read_bytes(), b"original")
                    if kind == "directory":
                        self.assertEqual(staged.read_bytes(), b"unrelated")
                        self.assertEqual((directory / "notes").read_bytes(), b"keep")
                    elif kind == "symlink":
                        self.assertEqual(directory.readlink(), moved)
                    elif kind == "file":
                        self.assertEqual(directory.read_bytes(), b"keep")
                    else:
                        self.assertFalse(os.path.lexists(directory))

    def test_moved_destination_parent_leaves_both_trees_intact(self) -> None:
        parent = self.root / "parent"
        parent.mkdir()
        moved = self.root / "moved"
        destination = parent / "result"
        with self.assertRaises(SystemExit) as error:
            with staged_output(destination) as staged:
                staged.write_bytes(b"original")
                parent.rename(moved)
                staged.parent.mkdir(parents=True)
                staged.write_bytes(b"unrelated")
                notes = staged.parent / "notes"
                notes.write_bytes(b"keep")
        self.assertIn(str(destination), str(error.exception))
        self.assertFalse(destination.exists())
        self.assertFalse((moved / destination.name).exists())
        self.assertEqual((moved / staged.parent.name / staged.name).read_bytes(), b"original")
        self.assertEqual(staged.read_bytes(), b"unrelated")
        self.assertEqual(notes.read_bytes(), b"keep")

    def test_cleanup_rechecks_staging_directory_after_install(self) -> None:
        link = os.link
        moved = self.root / "moved"

        def swap_after_link(source, destination, **kwargs):
            link(source, destination, **kwargs)
            source.parent.rename(moved)
            source.parent.mkdir()
            (source.parent / "notes").write_bytes(b"keep")

        with patch.object(os, "link", side_effect=swap_after_link):
            with staged_output(self.destination) as staged:
                staged.write_bytes(b"new")
        self.assertEqual(self.destination.read_bytes(), b"new")
        self.assertTrue((moved / staged.name).samefile(self.destination))
        self.assertEqual((staged.parent / "notes").read_bytes(), b"keep")

    def test_unverifiable_staging_directory_is_left_alone(self) -> None:
        lstat = Path.lstat
        blocked = None

        def deny_staging_directory(path):
            if path == blocked:
                raise PermissionError("cannot inspect staging directory")
            return lstat(path)

        for failure in (None, KeyboardInterrupt()):
            with self.subTest(failure=failure):
                expected = SystemExit if failure is None else type(failure)
                with patch.object(Path, "lstat", deny_staging_directory):
                    with self.assertRaises(expected) as error:
                        with staged_output(self.destination) as staged:
                            staged.write_bytes(b"partial")
                            blocked = staged.parent
                            if failure is not None:
                                raise failure
                if failure is None:
                    self.assertIn(str(self.destination), str(error.exception))
                else:
                    self.assertIs(error.exception, failure)
                self.assertFalse(self.destination.exists())
                self.assertEqual(staged.read_bytes(), b"partial")

    def test_invalid_destination_rejected_before_yield(self) -> None:
        for name, create in self.invalid_entries.items():
            with self.subTest(name=name):
                destination = self.root / name
                create(destination)
                before = destination.lstat()
                with self.assertRaises(SystemExit) as error:
                    with staged_output(destination):
                        self.fail("writer reached an invalid destination")
                self.assertIn(str(destination), str(error.exception))
                self.assertTrue(os.path.samestat(before, destination.lstat()))

    def test_invalid_destination_created_during_write_is_preserved(self) -> None:
        for name, create in self.invalid_entries.items():
            with self.subTest(name=name):
                destination = self.root / name
                with self.assertRaises(SystemExit) as error:
                    with staged_output(destination) as staged:
                        staged.write_bytes(b"new")
                        create(destination)
                        before = destination.lstat()
                self.assertIn(str(destination), str(error.exception))
                self.assertTrue(os.path.samestat(before, destination.lstat()))
                self.assertFalse(staged.parent.exists())
        self.assertEqual(self.target.read_bytes(), b"keep")
        self.assertFalse(self.missing.exists())

    def test_missing_or_non_regular_stage_is_never_installed(self) -> None:
        self.destination.write_bytes(b"old")
        before = self.destination.lstat()
        for name, create in {**self.invalid_entries, "missing": None}.items():
            with self.subTest(name=name):
                with self.assertRaises(SystemExit) as error:
                    with staged_output(self.destination) as staged:
                        if create is not None:
                            create(staged)
                self.assertIn(str(staged), str(error.exception))
                self.assertTrue(os.path.samestat(before, self.destination.lstat()))
                self.assertEqual(self.destination.read_bytes(), b"old")
                self.assertEqual(self.target.read_bytes(), b"keep")
                self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

    def test_writer_errors_and_interrupts_discard_partial_file(self) -> None:
        self.destination.write_bytes(b"old")
        for failure in (OSError("write failed"), KeyboardInterrupt()):
            with self.subTest(failure=failure):
                with self.assertRaises(type(failure)) as error:
                    with staged_output(self.destination) as staged:
                        staged.write_bytes(b"partial")
                        raise failure
                self.assertIs(error.exception, failure)
                self.assertEqual(self.destination.read_bytes(), b"old")
                self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

    def test_replace_error_preserves_destination_and_cleans_up(self) -> None:
        self.destination.write_bytes(b"old")
        with patch.object(Path, "replace", side_effect=OSError("replace failed")):
            with self.assertRaisesRegex(OSError, "replace failed"):
                with staged_output(self.destination) as staged:
                    staged.write_bytes(b"new")
        self.assertEqual(self.destination.read_bytes(), b"old")
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])


if __name__ == "__main__":
    unittest.main()
