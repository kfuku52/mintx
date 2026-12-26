from __future__ import annotations

import os
import tempfile
import unittest
from pathlib import Path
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
            staged.write_bytes(b"new")
            self.assertFalse(self.destination.exists())
        with staged_output(self.destination) as staged:
            staged.write_bytes(b"")
            self.assertEqual(self.destination.read_bytes(), b"new")
            written = staged.stat()
        self.assertTrue(os.path.samestat(written, self.destination.stat()))
        self.assertEqual(self.destination.read_bytes(), b"")
        self.assertEqual(self.destination.stat().st_mode, self.target.stat().st_mode)
        self.assertCountEqual(self.root.iterdir(), [self.destination, self.target])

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
