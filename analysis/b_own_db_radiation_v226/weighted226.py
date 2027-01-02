"""Strength-weighted exact mass decomposition of prior original surveys."""
from model226 import *
def prof(w):
 p={}
 for s,v in w.groupby('species'):
  v=v[~v.visitor.isin(set(v[['visitor','guild']].drop_duplicates().loc[lambda z:z.visitor.duplicated(False),'visitor']))]
  m=v.groupby('visitor').strength.sum()
  if len(m)<2:continue
  u=v.drop_duplicates('visitor').set_index('visitor').guild
  p[s]={k:(u[k],x) for k,x in m.items()}
 return p
def run(local):
 prefix='weighted_local' if local else 'weighted';f=P/'v225_owner'
 l=pd.read_csv(f/(prefix+'_links225.csv.gz'));q=pd.read_csv(f/(prefix+'_pairs225.csv.gz'))
 p={k:prof(w) for k,w in l.groupby(['provider','study','survey','island_id'])}
 if not local:
  l['strength']=l.strength/l.groupby(['provider','study','island_id','survey','species']).strength.transform('sum')
  for (pr,st,i),w in l.groupby(['provider','study','island_id']):p[(pr,st,'equal_survey_average',i)]=prof(w)
 rows=[]
 for x in q.itertuples(index=False):
  a=p[(x.provider,x.study,x.survey,x.i)][x.sa];b=p[(x.provider,x.study,x.survey,x.j)][x.sb]
  z=decompose(a,b);e=decompose({k:(v[0],1.) for k,v in a.items()},{k:(v[0],1.) for k,v in b.items()})
  assert np.isclose(z[0],1-x.mass_weighted) and np.isclose(e[0],1-x.mass_equal)
  rows.append(dict(x._asdict())|{k+'_weighted':v for k,v in zip(['idtv','gtv','comp'],z)}|{k+'_equal':v for k,v in zip(['idtv','gtv','comp'],e)})
 d=pd.DataFrame(rows)
 d['comp_delta']=d.comp_weighted-d.comp_equal
 d.to_csv(O/(prefix+'_226.csv.gz'),index=False)
 des={};dm={}
 ys=['idtv_weighted','gtv_weighted','comp_weighted','idtv_equal','gtv_equal','comp_equal','comp_delta']
 for ss,z in [('WOL_independent',d[~d.provider.eq('Jefferys')]),('Jefferys',d[d.provider.eq('Jefferys')])]:
  for ori,w in [('all',z),('consensus',z[z.consensus])]:
   for sc,q in [('within',w[~w.between]),('between',w[w.between])]:
    for lab,u in [('community',q),('congener',q[q.congener]),('different_flower',q[q.congener&q.color_symmetry.gt(0)])]:
     if u.empty:continue
     tag=f'{prefix}/{ss}/{ori}/{sc}/{lab}';ks=['block','pair','i','j','genus']
     c=u.groupby(ks+['study','survey'],as_index=False)[ys].mean().groupby(ks+['study'],as_index=False)[ys].mean().groupby(ks,as_index=False)[ys].mean()
     ans=summary(c,ys);ans['rows']=len(u);ans['surveys']=int(u.survey.nunique());ans['studies']=int(u.study.nunique());des[tag]=ans
     ar=c.groupby(['block','pair'])[ys].mean().groupby('block').mean();dm[tag]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':ans['values'][y]} for y in ys}
 out={'receipt':{'rows':len(d),'consensus':int(d.consensus.sum()),'congeners':int(d.congener.sum())},'summaries':des,'descriptive_moments':dm,'moments':{},'models':{}}
 (O/(prefix+'_result226.json.gz')).write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print(prefix,len(d),flush=True)
if __name__=='__main__':
 run(False);run(True)
