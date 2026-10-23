import subprocess
from pathlib import Path
p=Path(__file__).resolve().parent
for name,cfg in [('baseline-batched',['baseline']),('candidate-batched',[])]:
 cmd=['rustc','-O','--edition=2021','-C','codegen-units=1','-C','lto=thin','-C','panic=abort']
 for x in cfg: cmd+=['--cfg',x]
 cmd += [str(p/'canonical-batched.rs'),'-o',str(p/name)]
 subprocess.run(cmd,check=True)
