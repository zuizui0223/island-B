"""Same observed dated plant pairs, climate and visitor guild contrasts.
Source-local morphotypes never assigned identities across survey/island.
Positive reported strengths are visit frequency, not effective pollen flow.
"""
from pathlib import Path
import sys,itertools,json,gzip,math
from functools import lru_cache
import pandas as pd,numpy as np
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v228_owner';O.mkdir(exist_ok=True)
for v in ['227','226','225','224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model226 import Pools,counts
from model224 import G,esqrt,hell
from rates221 import getclim,geo_data,ENV
from traits216 import trait_maps,attach
from model227 import maps_data
from tree221 import Tree
from model220 import fit,summary,support
def sqdist(a,b):return float(np.mean((a-b)**2))
def contrastvar(age,half=None):
 if half is None:return 2*age
 alpha=np.log(2)/half;return -np.expm1(-2*alpha*age)/alpha
def clean(d):
 c=d[['island_id','study','visitor_key','guild']].drop_duplicates()
 c=c[c.duplicated(['island_id','study','visitor_key'],False)]
 return d.merge(c[['island_id','study','visitor_key']].drop_duplicates().assign(bad=True),on=['island_id','study','visitor_key'],how='left').loc[lambda z:z.bad.isna()].drop(columns='bad')
def main():
 g,_=geo_data();geo=g.set_index('island_id');n=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 native=n.set_index(['island_id','species']);ng={k:w for k,w in n.groupby('island_id')}
 cc,ce=getclim();cf=[x for x in ENV]+[x+'_res' for x in ENV]
 cm=ce.set_index(['island_id','species']);cm=cm.dropna(subset=cf);cl={k:(v[:4],v[4:8]) for k,v in zip(cm.index,cm[cf].to_numpy())}
 gate500=set(cc.set_index(['island_id','species']).dropna(subset=cf).index)
 amap=maps_data()['expanded']
 @lru_cache(None)
 def af(i,gens):
  w=ng[i];w=w[~w.genus.isin(gens)].assign(af=lambda x:x.species.map(amap)).dropna(subset=['af'])
  return float(w.groupby('genus').af.mean().mean()) if w.genus.nunique()>=3 else np.nan
 raw=pd.read_csv(P/'v216_owner/named216.csv.gz')
 retained=pd.read_csv(P/'v224_owner/named224.csv.gz')
 named=raw.merge(retained[['island_id','species','visitor_key','guild']].drop_duplicates(),on=['island_id','species','visitor_key','guild'],how='inner')[['island_id','study','species','genus','visitor_key','guild']].drop_duplicates()
 named=clean(named)
 weight=pd.read_csv(P/'v225_owner/weighted_local_links225.csv.gz')
 # Preserve survey IDs for morphospecies. Within a study, multiple surveys averaged
 # separately for each plant. A morphotype counts only once per survey.
 weight['study']=weight.provider+'|'+weight.study+'|'+weight.survey.astype(str)
 weight['visitor_key']=weight.visitor.astype(str)
 weight=clean(weight)
 weighted=weight.copy()
 # survey-level normalization prevents survey size determining the guild distribution
 weighted['strength']=weighted.strength/weighted.groupby(['island_id','study','survey','species']).strength.transform('sum')
 weighted['equal']=1/weighted.groupby(['island_id','study','survey','species']).visitor_key.transform('nunique')
 trees={k:Tree(P/'v221_trees'/f'{k}.tre') for k in ['GBOTB','GBMB']}
 @lru_cache(None)
 def expected(c,d):
  return esqrt(np.array(c),d)
 rows=[];receipt={'named_links':len(named),'weighted_links':len(weighted),'weighted_surveys':int(weighted.survey.nunique()),'climate_profiles':len(cl),'weighted_provider':weighted.groupby('provider').size().to_dict(),'sources':{}}
 pooled=retained[['island_id','species','genus','visitor_key','guild']].drop_duplicates().assign(study='island_pooled')
 for mode,d in [('named',named),('weighted',weighted),('pooled',pooled)]:
  p=Pools(d,['island_id','study'])
  # Observed source-local pool, excluding entire focal genera.
  for study,w in d.groupby('study'):
   s={}
   for i,v in w.groupby('island_id'):
    if i not in geo.index:continue
    s[i]={}
    for sp,z in v.groupby('species'):
     if (i,sp) not in cl:continue
     if mode!='weighted':
      a=z.drop_duplicates('visitor_key')
      cnt=a.guild.value_counts().reindex(G,fill_value=0).to_numpy(float);eq=cnt/cnt.sum();qw=eq;degree=len(a)
     else:
      eq=z.groupby('guild').equal.sum().reindex(G,fill_value=0).to_numpy(float);eq/=eq.sum()
      qw=z.groupby('guild').strength.sum().reindex(G,fill_value=0).to_numpy(float);qw/=qw.sum()
      degree=z.groupby('survey').visitor_key.nunique().median()
     s[i][sp]=(eq,qw,float(degree))
   for (i,a),(j,b) in itertools.combinations_with_replacement(sorted(s.items()),2):
    gi,gj=geo.loc[i],geo.loc[j]
    if gi.archipelago!=gj.archipelago or gi.ori!=gj.ori:continue
    pairs=list(itertools.combinations(sorted(a),2)) if i==j else [(u,v) for u,v in itertools.product(sorted(a),sorted(b)) if u!=v]
    if not pairs:continue
    for tr,t in trees.items():
     ps=[(u,v) for u,v in pairs if u in t.tips and v in t.tips]
     if not ps:continue
     ages,sis=t.pairage([u for u,v in ps],[v for u,v in ps])
     for (u,v),age,sister in zip(ps,ages,sis):
      if not np.isfinite(age) or age<=0:continue
      gens=tuple(sorted(set([u.split()[0],v.split()[0]])))
      if len(gens)>1 and age>20:continue
      aa,aw,da=a[u];bb,bw,db=b[v]
      pa=p.pool((i,study),gens);pb=p.pool((j,study),gens)
      if pa is None or pb is None:continue
      x,y=cl[i,u];z,k=cl[j,v]
      phi=np.radians([gi.island_latitude,gj.island_latitude]);dl=np.radians(gi.island_longitude-gj.island_longitude)
      km=6371*2*np.arcsin(min(1,np.sqrt(np.sin((phi[0]-phi[1])/2)**2+np.cos(phi[0])*np.cos(phi[1])*np.sin(dl/2)**2)))
      # Equal survey-averaged guild distribution has no exact hypergeometric sampling degree.
      # Only named observations get that exact opportunity null.
      ne=np.nan
      if mode!='weighted':
       e=expected(pa['counts'],int(da));f=expected(pb['counts'],int(db))
       if e is not None and f is not None:ne=float(1-e@f)
      # Same native ledger for both endpoints (no inference of geographic ancestry).
      na,nb=native.loc[(i,u)],native.loc[(j,v)]
      row=dict(mode=mode,study=study,tree=tr,i=i,j=j,pair=i+'|'+j,block=gi.archipelago,origin=gi.ori,consensus=bool(gi.origin_gift=='oceanic' and gi.origin_manual=='oceanic' and gj.origin_gift=='oceanic' and gj.origin_manual=='oceanic'),genus='|'.join(gens),sa=u,sb=v,congener=len(gens)==1,sister=bool(sister),between=i!=j,age=age,logage=np.log(age),gate500=(i,u) in gate500 and (j,v) in gate500,min_degree=min(da,db),degree=np.log1p((da+db)/2),imbalance=abs(np.log1p(da)-np.log1p(db)),strict=bool(na.strict and nb.strict),strict_known=bool(na.status_known and nb.status_known),clim=sqdist(x,z),clim_res=sqdist(y,k),guild=hell(aa,bb),guild_weight=hell(aw,bw),guild_null=ne,guild_excess=hell(aa,bb)-ne,af=(af(i,gens)+af(j,gens))/2,dist=np.log1p(km),pool_gap=hell(np.array(pa['counts'])/sum(pa['counts']),np.array(pb['counts'])/sum(pb['counts'])))
      for col in ['area','outer','frag250','het','relief']:row[col]=(gi[col]+gj[col])/2
      for col in ['fd','poolrich','pooldegree','backup','backup_excess']:row[col]=(pa[col]+pb[col])/2
      for model,half in [('BM',None),('OU10',10)]:
       den=contrastvar(age,half)
       for col in ['clim','clim_res','guild','guild_weight','guild_excess']:
        row[col+'_'+model]=np.log1p(row[col]/den) if col!='guild_excess' else np.arcsinh(row[col]/den)
      rows.append(row)
  print(mode,'rows cumulative',len(rows),flush=True)
 a=pd.DataFrame(rows);fm,fn,_=trait_maps();a=attach(a,fm,fn)
 for mod,half in [('BM',None),('OU10',10)]:
  a['flower_'+mod]=np.log1p(a.color_symmetry/contrastvar(a.age,half))
 a.to_csv(O/'pairs228.csv.gz',index=False)
 for mode,v in a[a.tree.eq('GBOTB')].groupby('mode'):
  receipt['sources'][mode]={'rows':len(v),'exact_species_island_pairs':v[['i','j','sa','sb']].drop_duplicates().shape[0],'studies':v.study.nunique(),'islands':len(set(v.i)|set(v.j)),'archipelagos':v.block.nunique(),'oceanic_rows':int(v.consensus.sum()),'oceanic_archipelagos':v[v.consensus].block.nunique(),'congener_rows':int(v.congener.sum()),'weighted_mode_note':'morphotypes confined to individual survey, original reported visit strengths' if mode=='weighted' else 'named observed visitors only'}
 print(receipt,flush=True)
 M={};mom={};D={};dm={}
 def add(tag,q,ys,xs,inter=[],within=False):
  # De-duplicate same pair across source. Then equal-genus-pair units within island pair.
  key=['block','origin','pair','i','j','genus']
  cols=list(dict.fromkeys(ys+xs))
  q=q.dropna(subset=cols).groupby(key+['sa','sb'])[cols].mean().reset_index().groupby(key)[cols].mean().reset_index()
  r,m=fit(q,ys,xs,inter,'pair',within);M[tag]=r
  if m:mom[tag]=m
 def desc(tag,q,ys):
  key=['block','origin','pair','i','j','genus']
  q=q.dropna(subset=ys).groupby(key+['sa','sb'])[ys].mean().reset_index().groupby(key)[ys].mean().reset_index()
  if not len(q):return
  D[tag]=summary(q,ys);v=q.groupby(['block','pair'])[ys].mean().groupby('block').mean()
  dm[tag]={y:dict(n=len(v[y]),sum=float(v[y].sum()),sum2=float((v[y]**2).sum()),positive=int((v[y]>0).sum()),target=D[tag]['values'][y]) for y in ys}
 for (mode,tr),v in a.groupby(['mode','tree']):
  for tax,w in [('congener',v[v.congener]),('near10',v[v.age.le(10)]),('near20',v[v.age.le(20)])]:
   for ori,u in [('all',w),('oceanic',w[w.consensus])]:
    for scale,z in [('within',u[~u.between]),('between',u[u.between])]:
     for gate,q in [('degree1',z),('degree2',z[z.min_degree.ge(2)]),('degree2_climate500',z[z.min_degree.ge(2)&z.gate500])]:
      if gate=='degree2_climate500' and (tax!='near20' or tr!='GBOTB'):continue
      for mod in ['BM','OU10']:
       y=['clim_res_'+mod,'guild_'+mod]
       if mode=='weighted':y+=['guild_weight_'+mod]
       tag='/'.join([mode,tr,tax,ori,scale,gate,mod])
       if mod=='BM':desc(tag,q,['clim','clim_res','guild','guild_weight','fd','backup_excess'])
       red=['fd','backup_excess','degree','frag250','het']+(['dist','pool_gap'] if scale=='between' else [])
       full=red+['area','outer','poolrich','imbalance']
       add(tag+'/reduced',q,y,red)
       add(tag+'/full',q,y,full)
       if gate=='degree2':
        add(tag+'/within_arch',q,y,red,within=True)
        add(tag+'/assurance',q,y,red+['af'],[('af','backup_excess')])
        add(tag+'/absolute',q,['clim_'+mod]+y[1:],red)
        add(tag+'/flower',q,y[:2]+['flower_'+mod],red)
        add(tag+'/strict_endemic',q[q.strict & q.strict_known],y,red)
        if mode!='weighted':add(tag+'/opportunity',q,['clim_res_'+mod,'guild_excess_'+mod],red)
 receipt['attempts']=len(M);receipt['fit_models']=len(mom)
 (O/'result228.json.gz').write_bytes(gzip.compress(json.dumps(dict(receipt=receipt,models=M,moments=mom,summaries=D,descriptive_moments=dm),allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print('fit',len(mom),'attempt',len(M),flush=True)
if __name__=='__main__':main()
