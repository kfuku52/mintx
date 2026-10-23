import subprocess,sys
from pathlib import Path
p=Path(__file__).resolve().parent
for name in ['build-batched.py','run-batched.py']:
 subprocess.run([sys.executable,str(p/name)],check=True)
