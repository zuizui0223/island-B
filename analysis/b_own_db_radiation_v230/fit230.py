"""Same trait carrier, joint contrasts for strict endemic allocation and geographic plant turnover."""
from pathlib import Path
import sys,json,gzip
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v230_owner';sys.path.insert(0,str(H.parent/'b_own_db_radiation_v220'))
from model220 import fit,summary
def main():
 d=pd.read_csv(O/'pairs230.csv.gz',low_memory=False);D={};DM={};M={};mom={}
 key=['block','origin','pair','i','j','genus'];ys=['guild_tv','within','within_excess']
 def ag(q,cols,extra=[]):
  k=key+extra
  # First average duplicate study observations, then same geographic species pair, then genus-island-pair.
  return q.dropna(subset=cols).groupby(k+['sa','sb'],as_index=False)[cols].mean().groupby(k,as_index=False)[cols].mean()
 def desc(tag,q,cols):
  if q.empty:return
  q=q.dropna(subset=cols)
  if q.empty:return
  v=summary(q,cols);D[tag]=v
  s=q.groupby(['block','pair'])[cols].mean().groupby('block').mean()
  DM[tag]={y:dict(n=len(s[y]),sum=float(s[y].sum()),sum2=float((s[y]**2).sum()),positive=int((s[y]>0).sum()),target=v['values'][y]) for y in cols}
 def f(tag,q,y,x,inter=[],within=False,extra=[]):
  cols=list(dict.fromkeys(y+x));q=ag(q,cols,extra);r,m=fit(q,y,x,inter,'pair',within);M[tag]=r
  if m:mom[tag]=m
 for (mode,fam),data in d.groupby(['mode','family']):
  for origin,v in [('all',data),('oceanic',data[data.consensus])]:
   for label,w in [('congener',v[v.congener]),('near20',v[v.age.le(20)&~v.conspecific])]:
    for sc,z in [('within',w[~w.between]),('between',w[w.between])]:
     z=z[~z.conspecific].copy()
     for gate,q in [('degree1',z),('degree2',z[z.min_degree.ge(2)]),('measured2',z[z.min_degree.ge(2)&z.min_measured.ge(2)])]:
      if gate=='measured2' and fam not in ['mouth','body','body_wing','direct_move_typical','direct_move_max']:continue
      q=q.copy();q['geo_status']=np.where(q.strict_known,q.separate if sc=='between' else q.strict,np.nan).astype(float)
      q['within_minus_guild']=q['within']-q.guild_tv
      q['oceanic']=q.origin.eq('oceanic').astype(float)
      y=ys
      tag='/'.join([mode,fam,origin,label,sc,gate])
      cols=y+['within_rawlog','within_null','within_lower','identity_tv','within_tax_mass','shared_guild_mass','covered_fraction','eligible_mass','coverage']
      desc(tag+'/all',ag(q,cols),cols)
      for x,qq in [('endemic',q[q.geo_status.eq(1)]),('other',q[q.geo_status.eq(0)])]:
       desc(tag+'/'+x,ag(qq,cols),cols)
      x=['geo_status','logage','degree','coverage','eligible_mass','frag250','het']+(['dist'] if sc=='between' else [])
      f(tag+'/endemic',q,y,x)
      f(tag+'/endemic_reduced',q,y,['geo_status','logage','degree','eligible_mass']+(['dist'] if sc=='between' else []))
      f(tag+'/endemic_within_arch',q,y,x,within=True)
      f(tag+'/endemic_full',q,y,x+['area','outer','fd','poolrich','imbalance'])
      f(tag+'/geo_response',q,['geo_status'],['guild_tv','within','logage','degree','frag250','het']+(['dist'] if sc=='between' else []))
      f(tag+'/geo_response_inter',q,['geo_status'],['guild_tv','within','logage','degree','frag250','het']+(['dist'] if sc=='between' else []),[('guild_tv','frag250'),('within','frag250')])
      if gate=='degree2':
       f(tag+'/geo_context',q,['geo_status','guild_tv','within'],['logage','degree','area','outer','frag250','het','fd']+(['dist'] if sc=='between' else []))
       q=q[q.age2.gt(0)].copy();q['logage']=np.log(q.age2)
       f(tag+'/tree2',q,y,x)
   # Controlled between-island same species vs congeneric disparate species; exact
   # same genus x island pair in both groups, independent of current taxonomic richness.
   w=v[v.congener & v.between].copy()
   for gate,q in [('degree1',w),('degree2',w[w.min_degree.ge(2)]),('measured2',w[w.min_degree.ge(2)&w.min_measured.ge(2)])]:
    for contrast,k in [('distinct',q.copy()),('separate',q[q.conspecific|q.separate].copy())]:
     cols=ys+['within_rawlog','within_null','within_lower','identity_tv','within_tax_mass','coverage','eligible_mass']
     k['plant_turnover']=(~k.conspecific).astype(float)
     a=ag(k,cols,extra=['plant_turnover']);a=a[a.groupby(key).plant_turnover.transform('nunique').eq(2)]
     if a.empty:continue
     aa=a[a.plant_turnover.eq(1)].set_index(key)[cols];bb=a[a.plant_turnover.eq(0)].set_index(key)[cols]
     z=(aa-bb).reset_index();tag='/'.join(['matched_between',mode,fam,origin,gate,contrast])
     desc(tag+'/delta',z,cols);desc(tag+'/different',aa.reset_index(),cols);desc(tag+'/same',bb.reset_index(),cols)
     # Direct paired difference uses identical plant and geographic contexts.
     z['within_minus_guild']=z['within']-z.guild_tv
     desc(tag+'/difference_of_differences',z,['within_minus_guild'])
   # Direct scale interactions on distinct congener / <=20 Myr only, same archipelagos represented at both scales.
   for lab,z in [('congener',v[v.congener&~v.conspecific]),('near20',v[v.age.le(20)&~v.conspecific])]:
    q=z[z.min_degree.ge(2)&z.strict_known].copy()
    q['scale']=q.between.astype(float);q['geo_status']=np.where(q.between,q.separate,q.strict).astype(float)
    q=q[q.groupby('block').scale.transform('nunique').eq(2)].copy()
    if q.empty:continue
    q['dist_between']=np.where(q.between,q.dist-q.loc[q.between,'dist'].mean(),0)
    tag='/'.join(['scale',mode,fam,origin,lab])
    x=['scale','geo_status','logage','degree','eligible_mass','frag250','het','dist_between']
    f(tag+'/interaction',q,ys,x,[('scale','geo_status'),('scale','frag250')])
    f(tag+'/within_arch',q,ys,x,[('scale','geo_status'),('scale','frag250')],within=True)
 rec=json.loads((O/'carrier230.json').read_text());rec.update({'fit_models':len(mom),'attempts':len(M),'descriptive_panels':len(D)})
 (O/'result230.json.gz').write_bytes(gzip.compress(json.dumps(dict(receipt=rec,models=M,moments=mom,summaries=D,descriptive_moments=DM),allow_nan=False,separators=(',',':')).encode(),mtime=0));print('fit',len(mom),'attempts',len(M),'desc',len(D),flush=True)
if __name__=='__main__':main()
