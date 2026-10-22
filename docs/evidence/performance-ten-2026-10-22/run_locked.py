#!/usr/bin/env python3
import os,sys,fcntl,subprocess
from pathlib import Path
lab=Path('/tmp/mintx-perf-20261022')
env=os.environ.copy();env.update(CARGO_HOME=str(lab/'tools/cargo'),RUSTUP_HOME=str(lab/'tools/rustup'),CARGO_BUILD_JOBS='4')
env['PATH']=str(lab/'tools/cargo/bin')+':'+env['PATH']
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 sys.exit(subprocess.call(sys.argv[1:],env=env))
