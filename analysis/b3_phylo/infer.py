import json,csv,sys
from pathlib import Path
a=json.loads(Path(__file__).with_name('counts.json').read_text())
assert len(a)==24
print('region,mode,metric,observed,expected,delta,p_far,p_close,p_two_sided')
for r in a:
 low,equal,high=map(sum,zip(*r['counts']))
 assert low+equal+high==9999
 pf=(1+high+equal)/10000
 pc=(1+low+equal)/10000
 x,y=r['observed'],r['expected']
 print(r['region'],r['mode'],r['stat'],round(x,4),round(y,4),round(x-y,4),pf,pc,min(1,2*min(pc,pf)),sep=',')
print('Shared-tip check, each species keeps one tip across all islands')
with Path(__file__).with_name('shared.csv').open() as f:
 rows=list(csv.DictReader(f))
assert len(rows)==10
for r in rows:
 n=int(r['draws']);p=(1+int(r['ge']))/(1+n);q=(1+int(r['le']))/(1+n)
 if r['mode'] in ('all','fillers'):
    x=next(v for v in a if v['region']==r['region'] and v['stat']=='mean' and v['mode']==r['mode'])
    assert abs(x['observed']-x['expected']-float(r['delta']))<1e-7
 print(r['region'],r['mode'],'delta',round(float(r['delta']),2),'far',p,'two-sided',min(1,2*min(p,q)))
