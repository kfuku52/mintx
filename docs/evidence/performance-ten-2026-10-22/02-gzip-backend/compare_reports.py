import json,sys
from pathlib import Path
p=Path(sys.argv[1]);raw=json.loads((p/'raw.json').read_text());rows=raw['rows']
def semantic(row):return {k:v for k,v in row['report'].items() if not k.endswith(('_ms','_ns'))}
base=semantic(rows[0]);differences=[{'name':r['name'],'iteration':r['iteration'],'changed':{k:[base.get(k),v] for k,v in semantic(r).items() if base.get(k)!=v}} for r in rows if semantic(r)!=base]
result={'all_semantic_report_fields_identical':not differences,'fields_compared':len(base),'differences':differences}
(p/'semantic-report-comparison.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
