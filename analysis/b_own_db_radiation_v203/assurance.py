"""Separate focal reproductive state and nonfocal reproductive context.
Owner DB2 candidate direct categories are not all experimental measurements.
No sharing of owner identifiers in public aggregate replay."""
import sys,pathlib,json,zipfile,gzip,itertools,collections
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v202'))
from integrate202 import load,P
from dual import keep,breakdown
from paired_excess import model
O=P/'v203_owner';O.mkdir(exist_ok=True)
K=['island_id','genus','block'];Y=['guild_excess','replacement_excess','identity_excess']
D=['log_distance','pool_log_visitors','log_degree']
G=['fragment','climate_heterogeneity','outer_gap','nearest_island']
def readtraits():
 p=next((P/'db2_v10').rglob('*.zip'));z=zipfile.ZipFile(p)
 out={}
 for scope,fn in [('original','owner_direct_original'),('candidate','owner_direct_plus_source')]:
  a=pd.DataFrame(json.loads(z.read('work/'+fn+'.json')))
  a=a[a.resolved_for_primary.eq(True)].copy()
  for trait,short,states in [('autonomous_selfing_capacity','auto',{'absent':0,'autonomous':1}),('self_incompatibility','sc',{'SI':0,'SC':1})]:
   w=a[a.trait_name.eq(trait)].copy();w['value']=w.canonical_signature.map(states);w=w.dropna(subset=['value'])
   w=w[['accepted_species','value']].drop_duplicates();w=w[~w.accepted_species.duplicated(keep=False)]
   out[scope+'_'+short]=w.set_index('accepted_species').value
 for key in ('autofertility','exclusion_open','pollen_deficit'):
  a=pd.read_csv(P/'v197_owner'/f'{key}_species.csv.gz')
  out[key]=a.drop_duplicates('species').set_index('species').value
 for key in ('db2_bag_cross','combined_bag_cross'):
  f=O/(key+'_species.csv.gz')
  if f.exists():
   a=pd.read_csv(f);out[key]=a.set_index('species').value
 # Mallorca has four matched arms, autonomous/open is comparable to exclusion/open
 # only as an independently reported autonomous endpoint. Do not silently pool.
 # If original 2016 supplement was retrieved, endpoint-specific values read by source parser.
 f=O/'razanajatovo_values.csv.gz'
 if f.exists():
  a=pd.read_csv(f)
  for key in ['af_fruit','af_seed','sc_fruit','sc_seed']:
   b=a.dropna(subset=[key]);out['raz_'+key]=b.groupby('species')[key].median()
 return out
def context(frame,s,k,minn,ming):
 a=frame[['island_id','genus','species']].drop_duplicates().merge(s.rename('v'),left_on='species',right_index=True)
 g=a.groupby(['island_id','genus']).v.agg(['sum','size']).reset_index()
 t=g.groupby('island_id').agg(total=('sum','sum'),count=('size','sum'),ng=('genus','size'))
 q=frame[['island_id','genus']].drop_duplicates().merge(t,on='island_id').merge(g,on=['island_id','genus'],how='left')
 q['n']=q['count']-q['size'].fillna(0);q['g']=q.ng-q['size'].notna().astype(int)
 q[k]=(q.total-q['sum'].fillna(0))/q.n.where(q.n>0)
 return q[q.n.ge(minn)&q.g.ge(ming)].set_index(['island_id','genus'])[k]
def norm(v,group):
 w=1/group.groupby('island_id').island_id.transform('size')
 ok=v.notna()
 if not ok.any(): return v*np.nan
 mu=np.average(v[ok],weights=w[ok]);sd=np.sqrt(np.average((v[ok]-mu)**2,weights=w[ok]))
 return (v-mu)/sd if sd>1e-9 else v*np.nan
def prep_interactions(w,terms):
 w=w.copy()
 for a,b,k in terms:
  w[k]=norm(w[a],w)*norm(w[b],w)
 return w
def sup(w):
 return dict(pairs=len(w),units=len(w[K].drop_duplicates()),geographic_pairs=w.island_id.nunique(),genera=w.genus.nunique(),blocks=w.block.nunique(),strict_pairs=int(w.strict.sum()) if 'strict'in w else 0)
def main():
 n,l,reg=load();traits=readtraits()
 q=pd.read_csv(P/'v202_owner/dual_pairs.csv.gz',low_memory=False)
 q['outer_gap']=np.log1p(q.outer_gap.clip(lower=0));q['nearest_island']=np.log1p(q.nearest_island.clip(lower=0))
 q['i']=q.island_id.str.split('|').str[0];q['j']=q.island_id.str.split('|').str[1]
 cov={};rows={};out={};mom={};receipt={}
 observed=l[['island_id','genus','species']].drop_duplicates()
 for k,s in traits.items():
  cov[k]={'source_species':len(s),'native_species':int(s.index.isin(n.species).sum()),'network_species':int(s.index.isin(l.species).sum())}
  for a in ['sa','sb']:q[k+'_'+a]=q[a].map(s)
  q[k+'_focal']=q[[k+'_sa',k+'_sb']].mean(axis=1,skipna=False);q[k+'_diff']=(q[k+'_sa']-q[k+'_sb']).abs()
  for k2,frame,minimum,ming in [('native',n,5,3),('observed',observed,3,2)]:
   u=context(frame,s,k,minimum,ming)
   a=pd.Series(pd.MultiIndex.from_frame(q[['i','genus']]).map(u),index=q.index,dtype=float)
   b=pd.Series(pd.MultiIndex.from_frame(q[['j','genus']]).map(u),index=q.index,dtype=float)
   q[k+'_'+k2]=(a+b)/2
   cov[k][k2+'_context_islands']=int(u.index.get_level_values(0).nunique())
 q.to_csv(O/'assurance_pair_context.csv.gz',index=False)
 def fit(w,tag,ys,terms,interactions=()):
  z=w.dropna(subset=ys+terms).groupby(K)[ys+terms].mean().reset_index()
  z=prep_interactions(z,interactions);tt=terms+[a[2] for a in interactions]
  receipt[tag]=sup(w.dropna(subset=ys+terms))
  for y in ys:
   k=tag+'/'+y;r,b=model(z,y,tt,['mean']+tt);out[k]=r
   if b is not None:mom[k]=b
  if all(out[tag+'/'+y]['status']=='fit' for y in ys):
   for k in out[tag+'/'+ys[0]]['coefficients']:
    assert abs(sum(out[tag+'/'+y]['coefficients'][k]['beta'] for y in ys))<1e-8
 # Compare each endpoint on all observed different-species pairs and on the
 # same exact species' geographic reference when observed. Fixed m2,m3 panels;
 # m1 inclusive, reported as sensitivity (and used to assess strict coverage).
 for m in (1,2,3):
  z=q[q.degree.ge(m)].copy();co=z[z.conspecific];diff=z[~z.conspecific].copy()
  for y in ['guild_change','within_replacement','identity_equal']:
   lut={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
   def match(r):
    v=[lut[t] for t in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if t in lut];return np.mean(v) if v else np.nan
   diff[y+'_anchor']=diff[y]-diff.apply(match,axis=1)
  anch=['guild_change_anchor','within_replacement_anchor','identity_equal_anchor']
  for k in traits:
   for typ in ['focal','native','observed']:
    af=k+'_'+typ;gap=k+'_diff';w=diff.rename(columns={af:'assurance',gap:'assurance_gap'}).copy()
    w=w[w.assurance.notna()]
    tag=f'm{m}/{k}/{typ}'
    rows[tag]=sup(w)
    if not len(w):continue
    # Focal pair mean and difference; context excludes focal genus.
    t=['assurance']+(['assurance_gap'] if typ=='focal' else [])
    for panel,ww,ys in [('pool',w,Y),('anchor',w[w[anch[0]].notna()],anch)]:
     if not len(ww):continue
     fit(ww,tag+'/'+panel+'/main',ys,t+['fd','local_backup']+D)
     fit(ww,tag+'/'+panel+'/fd',ys,t+['fd','local_backup']+D,[('assurance','fd','assurance_fd')])
     fit(ww,tag+'/'+panel+'/distance',ys,t+['fd','local_backup']+D,[('assurance','log_distance','assurance_distance')])
     fit(ww,tag+'/'+panel+'/terrain',ys,t+['fd','local_backup']+D+G,[('assurance','fd','assurance_fd'),('assurance','log_distance','assurance_distance')])
 # Same-carrier comparison between original and provisional categorical values.
 for m in (1,2,3):
  for short in ['auto','sc']:
   z=q[q.degree.ge(m)&~q.conspecific].copy()
   for typ in ['focal','native','observed']:
    a='original_'+short+'_'+typ;b='candidate_'+short+'_'+typ;z1=z.dropna(subset=[a,b]).copy()
    for label,k in [('original',a),('candidate',b)]:
     w=z1.rename(columns={k:'assurance'})
     fit(w,f'common/m{m}/{short}/{typ}/{label}',Y,['assurance','fd','local_backup']+D,[('assurance','fd','assurance_fd')])
 # Direct categorical focal strata descriptive: exact same measured carrier.
 strata={}
 for m in (1,2,3):
  for k in ['original_auto','candidate_auto','original_sc','candidate_sc']:
   a=q[(q.degree.ge(m))&~q.conspecific&q[k+'_focal'].notna()].copy();a['stratum']=a[k+'_focal']
   for c,w in a.groupby('stratum'):
    z=w.groupby(K)[Y].mean().reset_index();weights=1/z.groupby('island_id').island_id.transform('size')
    strata[f'm{m}/{k}/{c}']={**sup(w),**{y:float(np.average(z[y],weights=weights)) for y in Y}}
 data=dict(coverage=cov,pair_support=rows,fit_support=receipt,strata=strata,results=out,moments=mom)
 (O/'assurance_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
 print('coverage',json.dumps(cov),flush=True);print('fits',len(mom),'attempts',len(out),flush=True)
 for k,r in out.items():
  if k.startswith(('m2/candidate_auto','m3/candidate_auto','m2/raz_af_fruit','m3/raz_af_fruit')) and r['status']=='fit' and ('guild_excess' in k or 'guild_change_anchor' in k):
   print(k,r['support'],{t:r['coefficients'][t] for t in ['assurance','assurance_fd','assurance_distance'] if t in r['coefficients']},flush=True)
if __name__=='__main__':main()
