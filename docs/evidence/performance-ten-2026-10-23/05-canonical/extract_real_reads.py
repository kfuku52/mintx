import gzip
from pathlib import Path
p=Path(__file__).resolve().parent
source=Path('/opt/benchmark/user/repos/mintx/work/real-rnaseq-drr016127-3m-20260720/data/pilot100k')
with (p/'real-reads-20000.txt').open('wb') as out:
 for mate in (1,2):
  with gzip.open(source/f'reads_{mate}.fq.gz','rb') as f:
   for _ in range(10000):
    f.readline();out.write(f.readline());f.readline();f.readline()
