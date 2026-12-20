import json
null={}
import numpy as np,pandas as pd
from scipy.stats import hypergeom
a=pd.read_csv('v27/private.csv')
a=a[a.pattern!='introduced,native'].copy()
a['I']=a.pattern.eq('introduced')
rows=[]
for level in ['family','genus']:
 for control in ['frequency','where']:
    dist=np.ones(1);obs=0;expected=0;num=den=0
    for _,b in a.groupby([level,control]):
        if b.I.nunique()!=2:continue
        m=len(b);k=b.covered.sum();n=b.I.sum()
        hits=(b.I&b.covered).sum()
        obs+=hits
        expected+=n*k/m
        num+=hits*(m-n-k+hits)/m
        den+=(n-hits)*(k-hits)/m
        dist=np.convolve(dist,hypergeom.pmf(np.arange(min(k,n)+1),m,k,n))
    assert abs(dist.sum()-1)<1e-8
    null[level+"_"+control]=[int(obs),dist.tolist()]
    rows.append([level,control,obs,expected,dist[obs:].sum(),num/den if den else None])
d=pd.DataFrame(rows,columns='rank control observed expected p_upper MH_OR'.split())
print(d.to_string(index=False))
d.to_csv('v27/exact.csv',index=False)
json.dump(null,open('v27/null.json','w'))
