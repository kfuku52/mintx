import fcntl,json,subprocess,time
from pathlib import Path
root=Path('/opt/benchmark/user/repos/mintx')
out=root/'work/performance-adoption-20261022/profile-baseline'
out.mkdir(exist_ok=True)
data=root/'work/real-rnaseq-drr016127-1m-20260720/data'
cmd=['/tmp/mintx-adoption-20261022/baseline/target/release/mintx-v2','--balanced','--threads','8','-1',str(data/'DRR016127.seed20260720.n1m_1.fq.gz'),'-2',str(data/'DRR016127.seed20260720.n1m_2.fq.gz'),'-o',str(out/'transcripts.fa'),'--report',str(out/'report.tsv'),'--work-dir',str(out/'tmp')]
with open('/tmp/mintx-perf-20261022/benchmark.lock','w') as lock:
 fcntl.flock(lock,fcntl.LOCK_EX)
 with (out/'stderr.txt').open('w') as stderr:
  started=time.perf_counter()
  p=subprocess.Popen(cmd,stdout=subprocess.DEVNULL,stderr=stderr)
  sample=subprocess.Popen(['/usr/bin/sample',str(p.pid),'180','5','-file',str(out/'sample.txt')],stdout=stderr,stderr=stderr)
  code=p.wait()
  sample_code=sample.wait()
 (out/'run.json').write_text(json.dumps({'cmd':cmd,'exit_code':code,'sample_exit_code':sample_code,'wall_with_profiler_s':time.perf_counter()-started,'purpose':'CPU profile only; not used as before/after timing evidence'},indent=2)+'\n')
 assert code==0
