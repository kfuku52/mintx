import gzip
import tempfile
import unittest
from pathlib import Path

from bench.sample_nested_pairs import digest, sample


class NestedPairsTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.files = [self.root / f"r{m}.gz" for m in (1, 2)]
        for m in (1, 2):
            self.write(m)

    def write(self, m, count=24, mate=None):
        with gzip.open(self.files[m - 1], "wt") as f:
            for i in range(count):
                f.write(f"@r{i}/{mate or m}\nACG\n+\nIII\n")

    def run_sample(self, out="out", **kwargs):
        return sample(self.files, [digest(p, "md5") for p in self.files],
                      self.root / out, small=5, large=16, **kwargs)

    def test_nested_ordered_and_reproducible(self):
        both = self.run_sample(both=True)
        small = self.run_sample("small")
        self.assertEqual(small["samples"][5], both["samples"][5])
        self.assertEqual(both["samples"][16]["bases"], 96)
        self.assertEqual(both["lengths"], [{3: 24}, {3: 24}])
        for m in (1, 2):
            def ids(size, m=m):
                lines = (self.root / "out" / f"{size}_{m}.fq").read_text().splitlines()
                return [int(row[2:-2]) for row in lines[::4]]
            self.assertEqual(len(set(ids(5))), 5)
            self.assertEqual(len(set(ids(16))), 16)
            self.assertEqual(ids(16), sorted(ids(16)))
            self.assertEqual(ids(5), [i for i in ids(16) if i in ids(5)])
        with self.assertRaises(FileExistsError):
            self.run_sample()

    def test_rejects_unpaired_wrong_mate_and_bad_quality(self):
        self.write(2, count=23)
        with self.assertRaisesRegex(ValueError, "unpaired"):
            self.run_sample()
        self.write(2, mate=1)
        with self.assertRaisesRegex(ValueError, "wrong mate"):
            self.run_sample()
        with gzip.open(self.files[1], "wb") as f:
            f.write(b"@r0/2\nACG\n+\nII\n")
        with self.assertRaisesRegex(ValueError, "invalid FASTQ"):
            self.run_sample()
        self.assertFalse((self.root / "out").exists())

    def test_checks_md5_and_both_depths(self):
        with self.assertRaisesRegex(ValueError, "MD5"):
            sample(self.files, ["bad"] * 2, self.root / "out")
        for m in (1, 2):
            self.write(m, count=10)
        with self.assertRaisesRegex(ValueError, "only 10"):
            self.run_sample()

    def test_rejects_id_mismatch_and_truncated_gzip(self):
        with gzip.open(self.files[1], "wb") as f:
            f.write(b"@different/2\nACG\n+\nIII\n")
        with self.assertRaisesRegex(ValueError, "unpaired"):
            self.run_sample()
        self.write(2)
        self.files[1].write_bytes(self.files[1].read_bytes()[:-5])
        with self.assertRaises(EOFError):
            self.run_sample()
        self.assertFalse((self.root / "out").exists())
