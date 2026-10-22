#!/usr/bin/env python3
"""Recreate isolated source + reader harness. Existing source directories are reused."""
from pathlib import Path
import shutil,subprocess,tarfile
root=Path('/opt/benchmark/user/repos/mintx');lab=Path('/tmp/mintx-perf-20261022');out=Path(__file__).resolve().parent
commit='cdae89a3aa56bc2cda92ac84e33de74808d9d3a1'
lab.mkdir(parents=True,exist_ok=True)
for label in ['baseline','candidate-01']:
 p=lab/label
 if not (p/'Cargo.toml').exists():
  archive=lab/(label+'.tar')
  with archive.open('wb') as f:subprocess.run(['git','archive',commit,'Cargo.toml','Cargo.lock','src','crates','AGENTS.md','.agents'],cwd=root,stdout=f,check=True)
  p.mkdir(exist_ok=True)
  with tarfile.open(archive) as t:t.extractall(p)
  archive.unlink()
  if label=='candidate-01':subprocess.run(['git','apply',str(out/'candidate.patch')],cwd=p,check=True)
for name in ['baseline','candidate']:
 p=lab/f'reader01-{name}';(p/'src').mkdir(parents=True,exist_ok=True)
 dep=lab/('baseline' if name=='baseline' else 'candidate-01')/'crates/mintx-io'
 (p/'Cargo.toml').write_text(f'[package]\nname="reader01-{name}"\nversion="0.1.0"\nedition="2021"\n[dependencies]\nanyhow="1.0"\nmintx-io={{path="{dep}"}}\n[profile.release]\nlto="thin"\ncodegen-units=1\npanic="abort"\n')
 shutil.copy2(out/'reader_scan.rs',p/'src/main.rs')
 shutil.copy2(lab/'baseline/Cargo.lock',p/'Cargo.lock')
print('Run run_reader.py, then run_locked.py cargo build --locked --release -p mintx-v2 --bin mintx-v2 in each isolated source; then ab_benchmark.py as documented.')
