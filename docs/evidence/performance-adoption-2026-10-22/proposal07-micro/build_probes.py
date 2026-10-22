import subprocess
from pathlib import Path
lab=Path('/tmp/mintx-adoption-20261022')
out=Path(__file__).resolve().parent
rustc=Path('/tmp/mintx-perf-20261022/tools/rustup/toolchains/stable-aarch64-apple-darwin/bin/rustc')
for name,src in [('baseline','baseline'),('candidate','candidate-07')]:
 deps=lab/src/'target/release/deps'
 cmd=[str(rustc),'--edition=2021','-C','opt-level=3','-C','lto=thin','-C','codegen-units=1','-C','panic=abort',str(out/'index_probe.rs'),'-L',f'dependency={deps}','-o',str(out/f'index-probe-{name}')]
 for crate in ['mintx_cdbg','mintx_kmer','mintx_evidence']:
  libs=list(deps.glob(f'lib{crate}-*.rlib'));assert len(libs)==1,(crate,libs)
  cmd+=['--extern',f'{crate}={libs[0]}']
 subprocess.run(cmd,check=True)
