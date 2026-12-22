import gzip
import io
import tempfile
import unittest
from pathlib import Path

from bench.sample_nested_pairs import digest
from bench.sample_nested_pairs import sample as sample_pairs
from bench.sample_nested_stream import sample


def record(i, mate):
    return f"@test.{i}/{mate}\nATGC\n+\nIIII\n".encode()


class NestedStreamTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.single = b"".join(record(i, 1) for i in range(20))
        self.paired = b"".join(record(i, m) for i in range(20) for m in (1, 2))

    def test_same_draws_as_paired_files_and_single_reads(self):
        files = [self.root / f"r{m}.fq.gz" for m in (1, 2)]
        for m, path in enumerate(files, 1):
            with gzip.open(path, "wb") as f:
                for i in range(20):
                    f.write(record(i, m))
        expected = sample_pairs(files, [digest(p, "md5") for p in files],
                                self.root / "ena", 3, 12, 52, True)
        paired = sample(io.BytesIO(self.paired), 20, self.root / "paired",
                        paired=True, small=3, large=12, seed=52)
        single = sample(io.BytesIO(self.single), 20, self.root / "single",
                        small=3, large=12, seed=52)
        self.assertEqual(paired["samples"], expected["samples"])
        for size in (3, 12):
            self.assertEqual(single["samples"][size]["bases"], size * 4)
            self.assertEqual(single["samples"][size]["sha256"],
                             paired["samples"][size]["sha256"][:1])

    def test_bad_stream_never_publishes_sample(self):
        out = self.root / "result"
        for raw, paired, count in [
            (self.single, False, 19),
            (self.single, False, 21),
            (self.paired + record(20, 1), True, 21),
            (self.paired.replace(b"test.19/2", b"test.29/2"), True, 20),
            (self.paired, False, 40),
            (self.single, True, 10),
        ]:
            with self.subTest(paired=paired, count=count), self.assertRaises(ValueError):
                sample(io.BytesIO(raw), count, out, paired=paired, small=2, large=5)
            self.assertFalse(out.exists())
