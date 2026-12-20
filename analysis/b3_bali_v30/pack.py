import json,pandas as pd
r=pd.read_csv('v30/results.csv')
z=pd.read_csv('v30/leave.csv')
out={}
def stats(d):
 return [len(d),int(d.count()),int((d<-.001).sum()),int((d>.001).sum()),float(d.sum()),float(d.min()) if d.count() else None,float(d.max()) if d.count() else None]
for (tree,mode,model),q in r.groupby(['tree','mode','model']):
 v=q.set_index('source').D
 item={s:stats(v.loc[[s]]) for s in ['geo_k5','geo_k10','geo_k20','geo50_climate10']}
 for source in list(item):item[source+'_jack']=stats(v[v.index.str.startswith(source+'-minus')])
 if mode=='direct':item['subsets']=stats(v[v.index.str.startswith('sub_')])
 for lo,hi in [(1,6),(7,16),(17,20)]:item[f'k{lo}-{hi}']=stats(v.loc[['prefix'+str(j) for j in range(lo,hi+1)]])
 for s in ['geo_k5','geo_k10']:
    u=z[(z.tree==tree)&(z['mode']==mode)&(z.model==model)&(z.source==s)]
    if len(u):item[s+'_omit_taxon']=stats(u.D)
 out['/'.join([tree,mode,model])]=item
json.dump(out,open('v30/aggregate.json','w'),allow_nan=False,separators=(',',':'))
