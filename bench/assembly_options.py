"""Preserve assembly-only workloads across MinTx CLI versions."""
from functools import lru_cache
import os
import subprocess


def explicit_outputs(binary):
    """Probe each build outside timing, including when comparing to an older release."""
    info = os.stat(binary)
    identity = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)
    return ["--no-default-outputs"] if _supports_opt_out(binary, identity) else []


@lru_cache(maxsize=16)
def _supports_opt_out(binary, identity):
    help_text = subprocess.check_output([binary, "assemble", "--help"])
    return b"--no-default-outputs" in help_text.split()
