import subprocess,shutil,json
from pathlib import Path
out=Path(__file__).resolve().parent;deps=Path('/tmp/mintx-perf-20261022/baseline/target/release/deps')
subprocess.run(['rustc','--edition=2021','-O','-C','panic=abort','-C','lto=thin',str(out/'collect_observations.rs'),'-L','dependency='+str(deps),'--extern','mintx_kmer='+str(next(deps.glob('libmintx_kmer*.rlib'))),'--extern','mintx_io='+str(next(deps.glob('libmintx_io*.rlib'))),'-o',str(out/'collect_observations')],check=True)
subprocess.run([str(out/'collect_observations'),'/opt/benchmark/user/repos/mintx/work/real-rnaseq-drr016127-3m-20260720/data/pilot100k/reads_1.fq.gz',str(out/'observations')],check=True)
run=next((out/'observations').glob('count-*'));dest=out/'real-buckets';dest.mkdir(exist_ok=True)
for i in [0,1,7,31]:shutil.copy2(run/f'bucket-{i:05}.obs',dest/f'bucket-{i:05}.obs')
shutil.rmtree(out/'observations')
