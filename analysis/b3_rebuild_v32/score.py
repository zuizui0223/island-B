"""Rebuild aggregate trait graphs and score owner-derived comparison panels."""
from pathlib import Path
from statistics import median
import json,csv,itertools
base=Path(__file__).parent
space=json.loads((base/'space.json').read_text())
panels=json.loads((base/'contrasts.json').read_text())
with open('graphs.csv','w') as f:
 w=csv.writer(f)
 w.writerow('model species profiles rare directed_edges eligible_islands qualifying_gaps'.split())
 for name,((n,nr,ne,islands,gaps),data) in space.items():
    assert n==sum(b for _,b,_ in data)
    assert all(1<=g<=b for _,b,g in data)
    assert len(set(tuple(x) for x,_,_ in data))==len(data)
    limit={'one_genus':1,'three_genera':3}.get(name,2)
    targets=[x for x,b,g in data if g<=limit]
    edges=sum(sum(i!=j for i,j in zip(x,y,strict=True))==1 for x in targets for y,_,_ in data)
    assert (len(targets),edges)==(nr,ne)
    w.writerow([name,n,len(data),len(targets),edges,islands,gaps])
assert space['legacy'][0][:3]==[2214,37,345]
assert space['six'][0][:3]==[2214,149,952]
with open('origin.csv','w') as f:
 w=csv.writer(f)
 w.writerow('panel matched_cells islands native introduced ties mean_D components p_two_sided'.split())
 for k,(c,n,a,b,total,h,tail) in panels.items():
    assert c>=n>=a+b and 1<=h<=n and 2<=tail<=2**h
    w.writerow([k,c,n,a,b,n-a-b,round(total/n,5),h,tail/2**h])
for tree in ('ALLMB','ALLOTB'):
 assert panels[f'six/regional/{tree}/all'][:4]==[36,18,8,8]
 z=[v for k,v in panels.items() if k.startswith('stress') and tree in k]
 assert len(z)==64
 ds=[v[4]/v[1] for v in z]
 print(tree,'64 structural stress runs, D range and median',min(ds),max(ds),median(ds),'positive',sum(x>0 for x in ds),'minimum p',min(v[-1]/2**v[-2] for v in z))
