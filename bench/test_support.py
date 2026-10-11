"""Helpers for testing bench CLI behavior without repeated interpreter startup."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path
from unittest.mock import patch


def run_main(script: Path, arguments: list[str]) -> None:
    """Run the real argument parser and main; keep subprocess CLI smoke tests too.

    Modules are reused between cases, but argv and the import path are restored
    even if parsing or execution fails. This helper is for successful invocations
    whose file outputs are asserted by the caller.
    """
    with (
        patch.object(sys, "argv", [str(script), *arguments]),
        patch.object(sys, "path", [str(script.parent), *sys.path]),
    ):
        module = importlib.import_module(script.stem)
        status = module.main()
    if status != 0:
        raise AssertionError(f"{script.name} returned {status}, expected 0")
