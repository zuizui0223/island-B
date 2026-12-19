"""Conditional origin contrasts and exact spatial sign tests."""
from pathlib import Path
import json,itertools
p=Path(__file__).parent
data=json.loads((p/'aggregate.json').read_text())
prior=json.loads((p.parent/'b3_origin/counts.json').read_text())
print('tree rule scope constraint islands observed expected p_far p_two spatial_two')
for r in data:
 k=r['positive']+r['negative'];n=r['assignments']
 assert k<=r['blocks']<=r['islands'] and n>=max(r['hi'],r['lo']) and r['hi']+r['lo']>=n+1
 if r['restriction']=='linked':
    a=next(t for t in prior if all(t[c]==r[c] for c in ['tree','rule','geo']))
    assert abs(r['delta']-a['diff'])<.00001 and r['islands']==a['islands']
    assert n<=a['counts'][0]
 sign=sum(abs(sum(s))>=abs(r['positive']-r['negative']) for s in itertools.product([-1,1],repeat=k))/2**k
 print(r['tree'],r['rule'],r['geo'],r['restriction'],r['islands'],round(r['delta'],3),round(r['expected'],3),round(r['hi']/n,6),round(min(1,2*min(r['hi'],r['lo'])/n),6),sign)
