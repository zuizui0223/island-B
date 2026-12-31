"""Same study cross-island sister comparisons; no requirement to co-occur."""
import argparse,json,pathlib,sys,collections,itertools,zipfile
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v180'))
from calibrate import readmaster,ident,prep,alpha,beta,conditional_null
def run(p,out):
 # Same eligibility and native-status filtering as carrier.readmaster,
 # but no need to decompress the unrelated floral evidence table.
 with zipfile.ZipFile(p/'master.zip') as z:
  el=pd.read_csv(z.open(next(k for k in z.namelist() if k.endswith('/acquisition_status_by_species.csv.gz'))),compression='gzip',usecols=['angiosperm_analysis_eligible','accepted_species'])
 eligible=set(el.loc[el.angiosperm_analysis_eligible.astype(str).str.lower().eq('true'),'accepted_species'])
 n=pd.read_csv(p/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status']).rename(columns={'accepted_species':'species'})
 n=n[n.origin_status.eq('native')&n.species.isin(eligible)&n.species.str.fullmatch(r'[A-Z][a-zA-Z-]+ [a-z][a-z-]+',na=False)].copy();n['genus']=n.species.str.split().str[0];n=n[['island_id','species','genus']].drop_duplicates()
 assert n.species.nunique()==51881 and n.island_id.nunique()==425
 names=n[['species','genus']].drop_duplicates();names['plant_key']=names.species.map(lambda z:ident('plant',z))
 def match(f):
  q=pd.read_csv(p/'v183_network'/f,keep_default_na=False,dtype={'island_id':str}).merge(names,on='plant_key',validate='many_to_one')
  return q[q.plant_genus.eq(q.genus)].drop(columns='plant_genus')
 glob=match('global.csv.gz');loc=match('local.csv.gz').merge(n,on=['island_id','species','genus'],validate='many_to_one')
 gm=pd.concat([glob[['visitor_key','guild']],loc[['visitor_key','guild']]]).drop_duplicates();gm=gm[~gm.guild.isin(['unresolved',''])];gm=gm[~gm.visitor_key.duplicated(keep=False)]
 reg=gm.set_index('visitor_key').guild.to_dict();loc=prep(loc,reg)
 guilds=sorted(set(reg.values()));gmap={v:i for i,v in enumerate(guilds)}
 vi={v:i for i,v in enumerate(reg)};vg=np.array([gmap[reg[v]] for v in vi],dtype=np.int8)
 d=pd.read_csv(p/'v182_af_coded_pairs.csv.gz');target=set(z for x in d.pair_key for z in x.split('|'))
 geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str});rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
 # A study can support a fixed pair only if both target species appear
 # somewhere in that study; filter before the expensive profile construction.
 bysp=loc[loc.species.isin(target)].groupby('species').study.agg(set).to_dict()
 candidate=set()
 for pair in d.pair_key.unique():
  a,b=pair.split('|');candidate.update(bysp.get(a,set())&bysp.get(b,set()))
 loc=loc[loc.study.isin(candidate)]
 print('candidate studies',len(candidate),'claims',len(loc),flush=True)
 profiles=collections.defaultdict(dict)
 for (i,s),q in loc.groupby(['island_id','study'],sort=False):
  q=q[['species','genus','visitor_key','guild']].drop_duplicates()
  if not q.species.isin(target).any():continue
  c=q[q.guild.ne('unresolved')].copy();c['vid']=c.visitor_key.map(vi).astype(int)
  for sp,w in q[q.species.isin(target)].groupby('species'):
   a=np.sort(c.loc[c.species.eq(sp),'vid'].unique())
   if len(a)<2 or len(a)/len(w)<.5:continue
   g=w.genus.iloc[0];w0=q[q.genus.ne(g)];c0=c[c.genus.ne(g)];v=c0.vid.unique()
   fd=alpha(np.bincount(vg[v],minlength=len(guilds)).astype(float)) if len(v)>=5 and len(w0)>=10 and w0.species.nunique()>=3 and len(c0)/len(w0)>=.5 else np.nan
   profiles[sp][(i,s)]=(a,np.bincount(vg[a],minlength=len(guilds)).astype(float),fd)
 print('profile plants',len(profiles),flush=True)
 rec={};rows=[]
 for dist in [250,500]:
  gr=geo.set_index('island_id').assign(region=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')).region.map(lambda x:f'{dist}:{x}').to_dict()
  q=d[d.protocol.eq('range'+str(dist))]
  for r in q.itertuples():
   a,b=r.pair_key.split('|');A=profiles.get(a,{});B=profiles.get(b,{})
   if not A or not B:continue
   aa=[(i,s,v) for (i,s),v in A.items() if gr.get(i)==r.region];bb=[(i,s,v) for (i,s),v in B.items() if gr.get(i)==r.region]
   for (i,s,x),(j,t,y) in itertools.product(aa,bb):
    if s!=t:continue
    av,ag,fd=x;bv,bg,fd2=y
    sh=np.intersect1d(av,bv,assume_unique=True);sc=np.bincount(vg[sh],minlength=len(guilds)).astype(float)
    be=beta(ag,bg);nu=conditional_null(sc,ag+bg-2*sc,len(av)-len(sh))
    rows.append(dict(protocol=r.protocol,region=r.region,block=r.block,pair_key=r.pair_key,genus=r.genus,study=s,island_a=i,island_b=j,cross_island=i!=j,disjoint=r.disjoint,informative=r.feasible_width>0,background_FD=(fd+fd2)/2,alpha=(alpha(ag)+alpha(bg))/2,beta=be,excess_beta=be-nu))
 a=pd.DataFrame(rows,columns=['protocol','region','block','pair_key','genus','study','island_a','island_b','cross_island','disjoint','informative','background_FD','alpha','beta','excess_beta'])
 a.to_csv(p/'v184_sister_bridge.csv.gz',index=False)
 for dist in [250,500]:
  h=a[a.protocol.eq('range'+str(dist))]
  rec[str(dist)]={}
  for k,z in [('all',h),('cross_island',h[h.cross_island.eq(True)]),('disjoint',h[h.disjoint.eq(1)]),('informative_both_FD',h[h.informative.eq(True)&h.background_FD.notna()]),('disjoint_both_FD',h[h.disjoint.eq(1)&h.background_FD.notna()])]:
   rec[str(dist)][k]={'records':len(z),'pair_region_rows':len(z[['region','pair_key']].drop_duplicates()),'pairs':z.pair_key.nunique(),'blocks':z.block.nunique(),'studies':z.study.nunique()}
 (out/'bridge.json').write_text(json.dumps(rec,indent=2,allow_nan=False));print(json.dumps(rec,indent=2),flush=True)
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--private',required=True,type=pathlib.Path);a.add_argument('--out',required=True,type=pathlib.Path);v=a.parse_args();run(v.private,v.out)
