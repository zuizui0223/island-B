"""Additional scale contrast and within-study degree diagnostic.
Direct between × AF × backup interaction, common archipelago support."""
from pathlib import Path
import gzip,json,sys
import pandas as pd,numpy as np
from scipy.stats import t
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v227_owner'
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v220'))
from model220 import fit,summary
def main():
 x=json.load(gzip.open(O/'result227.json.gz'));m=x['models'];mom=x['moments'];s=x['summaries'];d=x['descriptive_moments'];p=pd.read_csv(O/'pairs227.csv.gz',low_memory=False)
 p=p[p.scope.eq('congener')]
 for typ in ['expanded','raz','raz_fruit','raz_seed']:
  for ori,w in [('all',p[p.trait_source.eq(typ)]),('consensus',p[p.trait_source.eq(typ)&p.consensus])]:
   for carrier in ['common_arch','common_genus']:
    z=w.copy();keys=['block'] if carrier=='common_arch' else ['block','genus']
    u=z.groupby(keys).between.nunique().reset_index();z=z.merge(u[u.between.eq(2)][keys],on=keys)
    z['between01']=z.between.astype(float);z['af_shadow']=z.af;z['backup_shadow']=z.backup_excess
    for ys in [['idtv','gtv','comp'],['gtv','flower']]:
     cols=['af_shadow','backup_shadow','between01','fd','logage','degree','dist'];q=z.dropna(subset=ys+cols).groupby(['block','origin','pair','i','j','genus'],as_index=False)[ys+cols].mean()
     tag=f'scale/{typ}/{ori}/{carrier}/{ys[0]}_{ys[-1]}'
     if q.empty:continue
     wt=1/q.groupby('pair').pair.transform('size');A=q.af_shadow-np.average(q.af_shadow,weights=wt);B=q.backup_shadow-np.average(q.backup_shadow,weights=wt)
     q['ab']=A*B
     r,mm=fit(q,ys,cols+['ab'],[('af_shadow','between01'),('backup_shadow','between01'),('ab','between01')],'pair')
     m[tag]=r
     if mm:mom[tag]=mm
 ff=pd.read_csv(O/'focal227.csv.gz')
 for (mode,typ),g in ff.groupby(['context','trait_source']):
  for ori,w in [('all',g),('consensus',g[g.consensus])]:
   for gate in [3,4]:
    a=[]
    for (i,st),q in w.groupby(['i','study']):
     if q.species.nunique()<gate or q.af.nunique()<2 or q.degree.nunique()<2:continue
     a.append(dict(block=q.block.iloc[0],i=i,j=i,pair=i,genus='community',study=st,r=float(q.af.corr(q.degree))))
    if not a:continue
    q=pd.DataFrame(a);v=q.groupby(['block','pair','i','j','genus'],as_index=False).r.mean();tag=f'within_network/{mode}/{typ}/{ori}/min{gate}'
    an=summary(v,['r']);an['networks']=len(q);an['rows']=len(q);s[tag]=an
    a=v.groupby('block').r.mean();d[tag]={'r':{'n':len(a),'sum':float(a.sum()),'sum2':float(np.dot(a,a)),'positive':int((a>0).sum()),'target':an['values']['r']}}
 x['receipt']['scale_models']=sum(k.startswith('scale/') for k in mom);x['receipt']['within_network_panels']=sum(k.startswith('within_network/') for k in s)
 (O/'result227.json.gz').write_bytes(gzip.compress(json.dumps(x,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 for k,v in m.items():
  if k.startswith('scale/') and '/idtv_comp' in k:print(k,v['status'],v['support'],v.get('coef',{}).get('ab:between01'))
if __name__=='__main__':main()
