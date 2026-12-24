"""Start one user-session relay for an already installed campaign on a Mac."""
import argparse
import os
from pathlib import Path
import plistlib
import subprocess
import sys
import tempfile

import phase1


def launch(run, directory):
    relay = phase1.Relay(phase1.STORAGE, run, phase1.bundle(phase1.audit()))
    owner = relay.call("hgc", "status")["owner"]
    phase1.require(owner["lock"] == relay.lock, "wrong package")
    label = "org.mintx." + run
    # A single label excludes another launchd relay for this run. Leave an
    # interrupted submission stopped for reconciliation, even after a crash.
    job = dict(Label=label, RunAtLoad=True, KeepAlive=False, LaunchOnlyOnce=True,
               ProgramArguments=[sys.executable, "-BSu", str(phase1.ROOT/"bench/phase1.py"),
                                 "resume", "--storage", relay.storage, "--run", run],
               StandardOutPath=str(directory/"relay.log"), StandardErrorPath=str(directory/"relay.err"))
    path = directory/"job.plist"
    with path.open("xb") as f:
        plistlib.dump(job, f)
    print(label, directory, flush=True)
    subprocess.run(["/bin/launchctl", "bootstrap", f"gui/{os.getuid()}", str(path)], check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True)
    args = parser.parse_args()
    phase1.require(sys.platform == "darwin", "requires a Mac login session")
    os.umask(0o077)
    launch(args.run, Path(tempfile.mkdtemp(prefix="mintx-relay.", dir="/private/tmp")))
