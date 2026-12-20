import json
from pathlib import Path
p=Path(__file__).parent
a=json.loads((p/'aggregate.json').read_text())
b=json.loads((p/'block.json').read_text())
assert len(a['scores'])==88 and len(b)==96
for k,(total,neg,pos,s) in sorted(a['scores'].items()):
    assert min(neg,pos,total-neg-pos)>=0
    if k.endswith('/new') and '/direct/' in k:
        print(k,'n',total,'native',neg,'introduced',pos,'ties',total-neg-pos,'mean',round(s/total,4) if total else 'NA')
for k,(i,n,hist) in sorted(b.items()):
    B=sum(v for u,w,v in hist)
    assert B==(10000 if '/thin/' in k else 1)
    assert all(0<=u<=i and 0<=w<=n and v>0 for u,w,v in hist)
    assert (i,n)==((1,2) if k.endswith('three') else (9,2 if '/base/' in k else 4))
    ri=sum(u*v for u,w,v in hist)/B/i
    rn=sum(w*v for u,w,v in hist)/B/n
    print(k,'mean hits',round(ri*i+rn*n,5),'BA',round((ri+rn)/2,5),'beat majority',round(sum(v for u,w,v in hist if u+w>i)/B,5))
for k,cap in a['capacity'].items():
    assert cap==sorted(cap,reverse=True)
    print('independent',k,*cap)
