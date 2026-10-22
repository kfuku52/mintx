import json,subprocess
from pathlib import Path
out=Path(__file__).resolve().parent;lab=Path('/tmp/mintx-perf-20261022')
rows=[]
for name in ['baseline','candidate']:
 binary=lab/f'reader02-{name}'/'target/release/io_probe'
 for fixture in sorted((out/'fixtures').glob('*.gz')):
  r=subprocess.run([str(binary),str(fixture)],text=True,capture_output=True)
  rows.append({'backend':name,'fixture':fixture.name,'rc':r.returncode,'stdout':r.stdout,'stderr':r.stderr})
by={(r['backend'],r['fixture']):r for r in rows}
for f in ['single.fq.gz','concat.fq.gz']:
 assert by['baseline',f]['rc']==by['candidate',f]['rc']==0
 assert by['baseline',f]['stdout']==by['candidate',f]['stdout']
assert by['baseline','single.fq.gz']['stdout']==by['candidate','concat.fq.gz']['stdout']
for f in ['truncated.fq.gz','crc-error.fq.gz']:
 assert by['baseline',f]['rc']!=0 and by['candidate',f]['rc']!=0
(out/'fixtures-result.json').write_text(json.dumps({'all_pass':True,'rows':rows},indent=2)+'\n')
print('Gzip single-member / concatenated-members / truncation / CRC checks all passed')
