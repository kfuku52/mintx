from pathlib import Path
import subprocess,re,json,statistics
out=Path(__file__).resolve().parent
raw=[]
for case in ['random150','long']:
 for repeat in range(5):
  for variant in (['baseline','candidate'] if repeat%2==0 else ['candidate','baseline']):
   p=subprocess.run(['/usr/bin/time','-l','/tmp/mintx-perf-20261023/quality10-micro',variant,case,'100'],check=True,capture_output=True,text=True)
   rss=int(re.search(r'(\d+)\s+maximum resident set size',p.stderr).group(1))
   raw.append({'case':case,'repeat':repeat,'variant':variant,'peak_rss_bytes':rss,'stderr':p.stderr,'stdout':p.stdout})
(out/'raw/memory.json').write_text(json.dumps(raw,indent=2))
summary={case:{v:statistics.median(x['peak_rss_bytes'] for x in raw if x['case']==case and x['variant']==v) for v in ['baseline','candidate']} for case in ['random150','long']}
(out/'memory-summary.json').write_text(json.dumps(summary,indent=2))
