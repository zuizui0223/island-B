"""Direct species x island climates from authenticated full GBIF replay.
Compare distinct congeners and same-species geographic turnover within documented
archipelagos. All outcomes share the same rows in response-contrast models.
No observed distribution or visitation record establishes sisterhood or gene flow."""
import pathlib,sys,io,zipfile,hashlib,json,gzip,itertools,collections,functools
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v204'))
from floral import src,gaps
# floral imports v203 and earlier; select local loader explicitly.
sys.path.insert(0,str(pathlib.Path(__file__).parent))
from new_sources import load,P,O,prior
sys.path.insert(0,str(R/'b_own_db_radiation_v148'))
from seal import decrypt
from cryptography.hazmat.primitives import serialization
from pool import pool_context,portfolio,context
from dual import breakdown,keep
from paired_excess import model
from endemic_pairs import hav
from assurance import context as af_context,readtraits
from scipy.stats import t
K=['island_id','genus','block']
PINS={'sealed':'4747c6b0c9569008432cd304c017c85b70ef34fad2f57af56280157ad75e6b4b','recovery':'f295fe4ff80db4299a21c10f3546b393076f59cd75a4620b78aeed71b474f7e1'}
def climate(n):
 for typ,h in PINS.items():
  p=P/f'v157_centroid_{typ}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==h
 with zipfile.ZipFile(P/'v157_centroid_sealed.zip') as z:
  m=json.loads(z.read('centroid_receipt.json'));rr=json.loads(z.read('full_recovery_receipt.json'));assert rr['exact_archives']==103
  key=serialization.load_pem_private_key((P/'key.pem').read_bytes(),None);raw=decrypt(z.read('derived_centroids.sealed'),key)
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  assert json.loads(z.read('receipt.json'))==m
  a,b=[x for x in m['panels'] if x['name']=='climate'];env=a['env']
  assert a['unc']==500 and b['unc']==1000
  c,d=[pd.read_csv(z.open(x['member']),low_memory=False) for x in (a,b)]
  for x,q in [(a,c),(b,d)]:assert len(q)==x['centroids'] and not q.duplicated(['island_id','species']).any()
  for e in env:d[e]=(d[e]*b['sd'][e]+b['mean'][e]-a['mean'][e])/a['sd'][e]
  c['strict500']=True;d['strict500']=False;d=d.merge(c[['island_id','species']].assign(old=True),on=['island_id','species'],how='left');d=d[d.old.isna()].drop(columns='old');v=pd.concat([c,d],ignore_index=True)
 v=v.merge(n[['island_id','species']].drop_duplicates(),on=['island_id','species'],validate='one_to_one')
 r=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz').set_index('island_id')
 for e in env:
  k=e.replace('clim','bio')+'_mean';v[e+'_res']=v[e]-(v.island_id.map(r[k])-a['mean'][e])/a['sd'][e]
 return v,env,dict(archive_receipt=rr,centroids_500=a['centroids'],centroids_1000=b['centroids'],native_union=len(v),native_500=int(v.strict500.sum()),native_islands=v.island_id.nunique())
def js(a,b):
 if not a or not b:return np.nan
 p,q=collections.Counter(a.values()),collections.Counter(b.values())
 return .5*sum((np.sqrt(p[k]/len(a))-np.sqrt(q[k]/len(b)))**2 for k in p.keys()|q.keys())
def pair_carrier(n,l,reg,c,env):
 c0=c.set_index(['island_id','species']);d,pool=keep(l,reg)
 o=pd.read_csv(P/'v207_owner/origin_crosswalk.csv').dropna(subset=['archipelago','origin_manual'])
 # Use only explicit multi-island source archipelago, not spatial blocks or inferred membership.
 o=o[o.archipelago.str.strip().ne('')];o=o.set_index('island_id')
 g=pd.read_csv(P/'corrected_geo.csv').drop_duplicates('island_id').set_index('island_id')
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 st=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])][['island_id','species','endemic_status']].drop_duplicates()
 assert not st.duplicated(['island_id','species']).any()
 v=n.merge(st,on=['island_id','species'],validate='one_to_one');ranges=n.groupby('species').island_id.agg(set).to_dict();v['strict']=v.endemic_status.eq('endemic')&v.species.map(lambda x:len(ranges[x])==1)
 v['arch']=v.island_id.map(o.archipelago);v=v[v.arch.notna()]
 # All direct observed profiles or verified climate centroids; no outcome-dependent matching.
 qkeys=pd.MultiIndex.from_frame(v[['island_id','species']])
 v=v[qkeys.isin(c0.index)|qkeys.isin(list(d))|v.strict].copy()
 # Exclude focal genus from both island pools.
 ctx=pool_context(n,l,reg);ctx=ctx[ctx.plants.ge(5)&ctx.genera.ge(3)&ctx.visitors.ge(8)&ctx.links.ge(10)&ctx.pool_classified.ge(.5)].copy();ctx['fd']=1-ctx.pool_simp
 b=context(n,portfolio(l,reg),3,2);ctx=ctx.merge(b[['island_id','genus','local_backup']],on=['island_id','genus'],how='left',validate='one_to_one')
 af=af_context(n,readtraits()['combined_bag_cross'],'af',5,3)
 ctx['af']=pd.MultiIndex.from_frame(ctx[['island_id','genus']]).map(af)
 geo=pd.read_csv(P/'v190_macro.csv.gz',low_memory=False);geo=geo[geo.panel.eq('full')][['island_id','genus','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']]
 ctx=ctx.merge(geo,on=['island_id','genus'],how='left',validate='one_to_one').set_index(['island_id','genus'])
 # Use dicts for all numeric centroid quantities (no raw coords).
 cv=c.set_index(['island_id','species'])[env].apply(lambda r:r.to_numpy(float),axis=1).to_dict()
 rv=c.set_index(['island_id','species'])[[e+'_res' for e in env]].apply(lambda r:r.to_numpy(float),axis=1).to_dict()
 cells=c.set_index(['island_id','species']).n_cells.to_dict();strict500=c.set_index(['island_id','species']).strict500.to_dict()
 cc=ctx.to_dict('index');rows=[];sizes=collections.Counter()
 for (arch,gen),w in v.groupby(['arch','genus']):
  for (i,a),(j,b) in itertools.combinations(w.groupby('island_id'),2):
   if i not in g.index or j not in g.index:continue
   km=hav(g.loc[i,['island_latitude','island_longitude']].to_numpy(float),g.loc[j,['island_latitude','island_longitude']].to_numpy(float))
   if not np.isfinite(km) or km>1000:continue
   origin='oceanic' if o.loc[i,'origin_manual']==o.loc[j,'origin_manual']=='oceanic' else ('continental' if o.loc[i,'origin_manual']!='oceanic' and o.loc[j,'origin_manual']!='oceanic' else 'mixed')
   u,z=cc.get((i,gen)),cc.get((j,gen));p0,p1=pool(i,gen),pool(j,gen)
   base=dict(island_id=i+'|'+j,genus=gen,block=arch,origin=origin,log_distance=np.log1p(km),agreement=bool(o.loc[i,'origin_agree']==True and o.loc[j,'origin_agree']==True))
   if u is not None and z is not None:
    for k in ['fd','local_backup','af','pool_log_visitors','pool_classified','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']:base[k]=(u[k]+z[k])/2
    base['pool_guild']=js(p0,p1)
   for sa,st0 in a[['species','strict']].itertuples(index=False,name=None):
    for sb,st1 in b[['species','strict']].itertuples(index=False,name=None):
     e0,e1=(i,sa),(j,sb);x,y=d.get(e0),d.get(e1);cA,cB=cv.get(e0),cv.get(e1);st=bool(st0 and st1 and sa!=sb)
     # Keep strict and all directly dual-observed pairs; broad climate-only carrier separately.
     if not st and (x is None or y is None) and (cA is None or cB is None):continue
     r=dict(base,sa=sa,sb=sb,strict=st,conspecific=sa==sb,disjoint=not bool(ranges[sa]&ranges[sb]))
     if cA is not None and cB is not None:
      r['climate']=float(np.sum((cA-cB)**2));r['climate_res']=float(np.sum((rv[e0]-rv[e1])**2))
      r['climate500']=bool(strict500[e0] and strict500[e1]);r['log_cells']=np.log1p(min(cells[e0],cells[e1]))
     if x is not None and y is not None:
      a0,b0,c0=breakdown(x,y);r.update(degree=min(len(x),len(y)),log_degree=np.log1p(min(len(x),len(y))),guild=js(x,y),identity=1-len(set(x)&set(y))/len(set(x)|set(y)),guild_cross=a0,replacement=b0,identity_equal=c0)
      if p0 and p1:r['guild_excess']=r['guild']-js(p0,p1)
     rows.append(r)
 q=pd.DataFrame(rows)
 for k in ['fd','local_backup','af','pool_guild','log_degree','degree','guild','identity','climate_res','climate','climate500','log_cells','pool_log_visitors','pool_classified','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity','relief']:
  if k not in q:q[k]=np.nan
 for y in ['climate','climate_res']:q[y]=np.log1p(q[y])
 for y in ['outer_gap','nearest_island']:q[y]=np.log1p(q[y].clip(lower=0))
 return q
def support(w):
 return dict(pairs=len(w),units=len(w[K].drop_duplicates()),island_pairs=w.island_id.nunique(),islands=len(set(w.island_id.str.split('|').explode())),genera=w.genus.nunique(),archipelagos=w.block.nunique(),strict=int(w.strict.sum()),disjoint=int(w.disjoint.sum()))
def fit_multi(q,outs,terms,focus,within=False):
 w=q.dropna(subset=outs+terms).groupby(K)[outs+terms].mean().reset_index()
 if within:w=w[w.groupby('genus').island_id.transform('nunique').ge(2)].copy()
 support0=dict(rows=len(w),islands=w.island_id.nunique(),genera=w.genus.nunique(),blocks=w.block.nunique())
 if len(w)<max(25,5*(len(terms)+1)) or min(support0.values())<5:return {'status':'insufficient','support':support0},None
 wt=(1/w.groupby('island_id').island_id.transform('size')).to_numpy();wt*=len(w)/wt.sum()
 def std(y):
  a=w[y].to_numpy(float);m=np.average(a,axis=0,weights=wt);s=np.sqrt(np.average((a-m)**2,axis=0,weights=wt));return (a-m)/np.where(s>1e-10,s,1),s
 X,xsd=std(terms);Y,ysd=std(outs)
 if (ysd<=1e-10).any():return {'status':'constant','support':support0},None
 keep=xsd>1e-10;X=X[:,keep];names=[k for k,b in zip(terms,keep) if b]
 outcomes=outs+[outs[0]+'_minus_'+y for y in outs[1:]];Y=np.c_[Y,*[Y[:,0]-Y[:,i] for i in range(1,len(outs))]]
 if within:
  gc=pd.Categorical(w.genus).codes;den=np.bincount(gc,weights=wt)
  def demean(Z):return Z-np.column_stack([np.bincount(gc,weights=wt*Z[:,k])/den for k in range(Z.shape[1])])[gc]
  X=demean(X);Y=demean(Y)
  keep=np.sqrt(np.average(X**2,axis=0,weights=wt))>1e-9;X=X[:,keep];names=[k for k,b in zip(names,keep) if b]
 else:X=np.c_[np.ones(len(w)),X];names=['mean']+names
 if not set(focus)&set(names):return {'status':'constant focus','support':support0},None
 X*=np.sqrt(wt)[:,None];Y*=np.sqrt(wt)[:,None];xx=X.T@X;xy=X.T@Y
 if np.linalg.matrix_rank(xx)<X.shape[1] or np.linalg.cond(xx)>1e7:return {'status':'collinear','support':support0},None
 iv=np.linalg.inv(xx);B=iv@xy;res=Y-X@B;meat={};clusters={};coef={}
 for c in ['genus','block']:
  z=pd.Categorical(w[c]).codes;G=int(z.max()+1);clusters[c]=G
  H=[]
  for j in range(Y.shape[1]):
   u=X*res[:,j,None];U=np.column_stack([np.bincount(z,weights=u[:,k],minlength=G) for k in range(X.shape[1])]);H.append((U.T@U).tolist())
  meat[c]=H
 for f in names:
  if f not in focus:continue
  i=names.index(f);coef[f]={}
  for j,y in enumerate(outcomes):
   b=B[i,j];a={'beta':float(b)}
   for c,H in meat.items():
    G=clusters[c];se=np.sqrt(max(0,(iv@H[j]@iv)[i,i]*G/(G-1)));d=t.ppf(.975,G-1)*se;a[c]=[float(b-d),float(b+d)]
   coef[f][y]=a
 return dict(status='fit',support=support0,coefficients=coef),dict(terms=names,outcomes=outcomes,xx=xx.tolist(),xy=xy.tolist(),meat=meat,clusters=clusters,focus=focus)
def main():
 n,l,reg=load();c,env,receipt=climate(n);print('restored',receipt,flush=True)
 q=pair_carrier(n,l,reg,c,env);print('carrier',support(q),flush=True)
 F,_,_=src()
 for axis in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']:
  q[axis]=gaps(q,*F[axis])
 # True induced molecular-sister cases from frozen v176, not all congeners.
 s=pd.read_csv(P/'recovered_176/v176_pairs.csv.gz',usecols=['pair_key','strict','patristic']).drop_duplicates('pair_key')
 q['phylo_key']=['|'.join(sorted([a,b])) for a,b in zip(q.sa,q.sb)];q=q.merge(s.rename(columns={'pair_key':'phylo_key','strict':'phylo_strict'}),on='phylo_key',how='left',validate='many_to_one')
 q.to_csv(O/'pair_carrier.csv.gz',index=False);rr={};mm={};ss={};des={}
 def add(tag,w,ys,tt,within=False):
  z=w.dropna(subset=ys+tt);ss[tag]=support(z);a,b=fit_multi(z,ys,tt,['fd','local_backup','af','guild','db12_flower_primary_color'],within);rr[tag]=a
  if b is not None:mm[tag]=b
 def descript(w):
  return {k:({**support(v),'mean_guild':float(v.guild.mean()) if v.guild.notna().any() else None,'mean_identity':float(v.identity.mean()) if v.identity.notna().any() else None,'mean_climate':float(v.climate.mean()) if v.climate.notna().any() else None} if len(v) else support(v)) for k,v in [('all',w),('climate',w[w.climate.notna()]),('both',w[w.climate.notna()&w.guild.notna()]),('both_color',w[w.climate.notna()&w.guild.notna()&w.db12_flower_primary_color.notna()]),('both_symmetry',w[w.climate.notna()&w.guild.notna()&w.db12_floral_symmetry.notna()]),('both_form',w[w.climate.notna()&w.guild.notna()&w.db12_floral_form.notna()])]}
 for origin,w0 in [('all',q),('oceanic',q[q.origin.eq('oceanic')]),('continental',q[q.origin.eq('continental')]),('oceanic_agree',q[q.origin.eq('oceanic')&q.agreement])]:
  for scope,w in [('congeners',w0[~w0.conspecific]),('disjoint',w0[w0.disjoint]),('strict',w0[w0.strict]),('molecular',w0[w0.phylo_strict.eq(1)&~w0.conspecific]),('same_species',w0[w0.conspecific])]:
   for degree0 in [0,1,2,3]:
    z=w if degree0==0 else w[w.degree.ge(degree0)]
    tag=f'{origin}/{scope}/m{degree0}';des[tag]=descript(z)
    if degree0==0:continue
    if scope not in ['congeners','strict','disjoint','same_species'] or origin=='oceanic_agree' and scope!='congeners':continue
    y=['guild','identity','climate','climate_res']
    base=['fd','log_distance','pool_log_visitors','log_degree','log_cells'];full=base+['fragment','climate_heterogeneity','outer_gap','nearest_island']
    for spec,t0 in [('simple',['fd']),('adjusted',base),('geo',full),('assurance',base+['local_backup','af']),('pool_turnover',base+['pool_guild'])]:
     add(tag+'/'+spec,z,y,t0)
    if scope=='congeners':
     add(tag+'/within_genus',z,y,base,True)
     add(tag+'/strict500',z[z.climate500.eq(True)],y,base)
     for axis in ['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']:
      add(tag+'/'+axis,z,y+[axis],base)
  # Common focal same-species geographic reference; exact island pair x genus;
  # compare different species to measured same-species profiles, not inferred absence.
  for m in [1,2,3]:
   w=w0[w0.degree.ge(m)].dropna(subset=['guild','identity','climate','climate_res','fd','log_distance','pool_log_visitors','log_degree','log_cells'])
   by=w.groupby(K+['conspecific'])[['guild','identity','climate','climate_res','fd','log_distance','pool_log_visitors','log_degree','log_cells']].mean().reset_index()
   a=by[~by.conspecific].merge(by[by.conspecific],on=K,suffixes=('','_same'),validate='one_to_one');a['strict']=False;a['disjoint']=False
   for y in ['guild','identity','climate','climate_res']:a[y]-=a[y+'_same']
   if len(a):add(f'{origin}/anchor/m{m}',a,['guild','identity','climate','climate_res'],['fd','log_distance','pool_log_visitors','log_degree','log_cells'])
 dat=dict(receipt=receipt,source=json.load(open(O/'source_receipt.json')),support=ss,descriptives=des,results=rr,moments=mm)
 (O/'pair_results.json.gz').write_bytes(gzip.compress(json.dumps(dat,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('fits',len(mm),'attempts',len(rr),flush=True)
 for tag in ['all/congeners/m2','oceanic/congeners/m2','oceanic/strict/m1','oceanic/strict/m2','oceanic/congeners/m1']:
  print(tag,des[tag],flush=True)
 for k,r in rr.items():
  if r['status']=='fit' and '/congeners/m2/' in k:print(k,r['support'],r['coefficients'].get('fd'),flush=True)
if __name__=='__main__':main()
