#!/usr/bin/env python3
"""Tests for diagnose_path_records.py."""

from __future__ import annotations

import importlib.util
import sys
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_path_records.py")


def load_module():
    spec = importlib.util.spec_from_file_location("diagnose_path_records", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class DiagnosePathRecordsTest(unittest.TestCase):
    def test_component_path_unitigs_split_stitched_parts(self) -> None:
        module = load_module()

        unitigs = module.path_unitig_ids_from_header(
            "MinTx_cp1 len=10 path=MinTx_u1,MinTx_u2|MinTx_u3;MinTx_u4"
        )

        self.assertEqual(unitigs, ["MinTx_u1", "MinTx_u2", "MinTx_u3", "MinTx_u4"])


if __name__ == "__main__":
    unittest.main()
