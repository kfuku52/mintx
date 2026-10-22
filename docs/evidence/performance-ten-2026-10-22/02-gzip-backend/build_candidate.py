import subprocess
from pathlib import Path
lab=Path('/tmp/mintx-perf-20261022')
for cmd in [['cargo','build','--release','--manifest-path',str(lab/'reader02-candidate/Cargo.toml')],['cargo','build','--release','-p','mintx-v2','--bin','mintx-v2','--manifest-path',str(lab/'candidate-02/Cargo.toml')]]:
 subprocess.run(cmd,check=True)
