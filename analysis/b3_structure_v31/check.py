"""Score the aggregate export without redistributing the licensed records."""
import json,math
from pathlib import Path
z=json.loads(Path(__file__).with_name('aggregate.json').read_text())
assert len(z)==56
print('status/tree/model,cells,islands,native,introduced,ties,mean_D')
for key,(c,n,a,b,total) in sorted(z.items()):
    assert 0<=a+b<=n<=c and min(a,b)>=0 and math.isfinite(total)
    assert n or (not c and not total)
    print(key,c,n,a,b,n-a-b,round(total/n,4) if n else 'NA',sep=',')
for tree in ['ALLMB','ALLOTB']:
    d={k.split('/')[-1]:v for k,v in z.items() if k.startswith('regional/'+tree+'/')}
    assert d['original'][:2]==[63,17]
    assert d['strict'][:4]==[1,1,0,1] and abs(d['strict'][4]-9.5933)<.001
    assert d['leea_short'][1:4]==[4,3,1]
    assert d['individual'][1:4]==[4,0,2]
    assert all(d[m][1]==0 for m in ['detail','complete','no_Solanum'])
    assert z['explicit/'+tree+'/strict'][1]==0
    assert d['original'][1]>=d['petal'][1]>=d['fusion'][1]>=d['strict'][1]
