import pandas as pd
from run import resolved, support
d=pd.DataFrame({'reported_name':['A a','A b','B b','C c'],'flag':[1,0,1,1]})
m=pd.Series({'a a':'A a','a b':'A a','b b':'B b'})
x,k,c=resolved(d,m)
assert c=={'A a'} and k.to_dict()=={'B b':1} and x.acc.isna().sum()==1
z=pd.DataFrame({'subfamily':['P','P',None],'genus':['A','B','C'],'bil':[1,0,1]},index=['A a','B b','C c'])
a,b,f,rg,fg=support(z,k)
assert a['n']==b['n']==f['n']==1 and f['positive']==1 and f['negative']==0 and not rg and not fg
# Censored short studies are never converted to long flotation negatives.
from pathlib import Path
ev=pd.read_csv(Path(__file__).with_name('evidence.csv'))
assert ev.loc[ev.endpoint.eq('short_float'),'flag'].eq(1).all()
assert not ev.duplicated(['source_id','reported_name','endpoint']).any()
print('v68 tests passed')
