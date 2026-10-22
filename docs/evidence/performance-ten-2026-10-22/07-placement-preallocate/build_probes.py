import glob,os,subprocess,fcntl
from pathlib import Path
lab=Path('/tmp/mintx-perf-20261022');out=Path('/opt/benchmark/user/repos/mintx/work/performance-ten-20261022/07-placement-preallocate');rustc=lab/'tools/rustup/toolchains/stable-aarch64-apple-darwin/bin/rustc'
with (lab/'benchmark.lock').open('w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 for name,src in [('baseline','baseline'),('candidate','candidate-07')]:
  deps=lab/src/'target/release/deps';cmd=[str(rustc),'--edition=2021','-C','opt-level=3','-C','lto=thin','-C','codegen-units=1','-C','panic=abort',str(out/'index_probe.rs'),'-L',f'dependency={deps}','-o',str(out/f'index-probe-{name}')]
  for crate in ['mintx_cdbg','mintx_kmer','mintx_evidence']:
   libs=list(deps.glob(f'lib{crate}-*.rlib'));assert len(libs)==1,(crate,libs);cmd+=['--extern',f'{crate}={libs[0]}']
  subprocess.run(cmd,check=True)
