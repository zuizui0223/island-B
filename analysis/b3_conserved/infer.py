import csv,json,sys
from pathlib import Path
data=json.loads(Path(__file__).with_name('counts.json').read_text())
assert len(data)==20
w=csv.writer(sys.stdout,lineterminator='\n')
w.writerow('region model observed expected difference p_close p_two active_bins_or_upper_bound_islands'.split())
for d in data:
 x=d['obs']
 if 'counts' in d:
    l,e,g=map(sum,zip(*d['counts']))
    assert l+e+g==9999
    p=(1+l+e)/10000;q=(1+g+e)/10000
    mean=d['expected'];support=d['moving']
 else:
    # All simultaneous flip configurations of independent sets of disjoint exchanges
    v=[0.]
    for t in d['bins']:v.extend([x+t for x in v])
    assert len(v)==65536
    mean=x+sum(v)/len(v)
    assert abs(mean-x-sum(d['bins'])/2)<1.e-8
    p=sum(a<=1e-8 for a in v)/len(v);q=sum(a>=-1e-8 for a in v)/len(v)
    support=sum(abs(a)>1e-8 for a in d['bins'])
 w.writerow([d['region'],d['mode'],round(x,5),round(mean,5),round(x-mean,5),round(p,6),round(min(1,2*min(p,q)),6),support])
