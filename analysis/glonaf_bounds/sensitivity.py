import csv,json
from pathlib import Path
base=Path(__file__).parent
a=json.loads((base/'inputs.json').read_text())
for region,r in a.items():
    print(region)
    for k in ('strict_explicit','strict','regional'):
        total,known,unknown,hit=r[k]
        assert 0<=hit<=unknown<=total-known+1e-7
        print(k,'tagged + candidates (%)',round((known+hit)/total*100,3),'fraction of remaining unknown weight needed for majority (%)',round(max(0,total/2-known-hit)/(unknown-hit)*100,2))
    assert r['strict_explicit'][3]<=r['strict'][3]<=r['regional'][3]
