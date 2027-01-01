"""DB2 v12 floral character distances and observed visitor turnover on matched
species pairs. Distinguish structural absence, ordinal states and positive mm.
Native background assurance excludes focal genus. No genetic isolation inference."""
import sys,pathlib,json,zipfile,gzip
import numpy as np,pandas as pd
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'b_own_db_radiation_v203'))
from assurance import P,load,context,readtraits,prep_interactions,model,sup,K
O=P/'v204_owner';O.mkdir(exist_ok=True)
TYPES={'floral_symmetry':None,'floral_form':None,'flower_primary_color':None,'inflorescence_display':None,'tube_depth_class':{'absent_or_open':0,'shallow':1/3,'intermediate':2/3,'deep':1},'flower_size_class':{'very_small':0,'small':.25,'medium':.5,'large':.75,'very_large':1}}
Y=['guild_excess','replacement_excess','identity_excess']
A=['guild_change_anchor','within_replacement_anchor','identity_equal_anchor']
BASE=['fd','local_backup','log_distance','pool_log_visitors']
GEO=['area','outer_gap','nearest_island','fragment','climate_heterogeneity']
def db(scope):
 z=zipfile.ZipFile(next((P/('db2_'+scope)).rglob('*.zip')))
 t=pd.DataFrame(json.loads(z.read('work/owner_direct_plus_source.json')))
 return t[t.resolved_for_primary.eq(True)].copy()
def singleton(a,key,states):
 z=a[a.trait_name.eq(key)][['accepted_species','canonical_signature']].drop_duplicates()
 z=z[~z.accepted_species.duplicated(keep=False)&~z.canonical_signature.str.contains('|',regex=False,na=True)]
 if states is not None:z=z.assign(canonical_signature=z.canonical_signature.map(states)).dropna()
 return z.set_index('accepted_species').canonical_signature
def src():
 f={};v10=db('v10');v12=db('v12')
 for k,t in TYPES.items():
  f['db12_'+k]=(singleton(v12,k,t),'nominal' if t is None else 'ordinal')
  f['db10_'+k]=(singleton(v10,k,t),'nominal' if t is None else 'ordinal')
 # Structural absence is not 0 mm: retain state distance separately.
 for k in ('db12_tube_depth_class','db10_tube_depth_class'):
  s=f[k][0];f[k+'_positive_only']=(s[s.gt(0)],'ordinal')
 # independently compiled published source-backed positive measurements
 e=pd.read_csv(P/'v200_owner/extra_flower_traits.csv.gz')
 for k,w in e.groupby('axis'):
  s=w[w.value.gt(0)].groupby('species').value.median()
  f[k]=(s,'logmm' if any(x in k for x in ('length','depth','diameter','tube','corolla')) else 'logvalue')
 a=pd.read_csv(P/'v200_sources/rewards/Flower_trait_lookup.csv',encoding='latin1',low_memory=False)
 a['species']=a.Species.str.replace('_',' ',regex=False).str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)',expand=False)
 a['value']=pd.to_numeric(a.Tube_length,errors='coerce')
 a=a[a.species.notna()&a.Source.notna()&a.value.between(.01,500)]
 f['literature_tube']=(a.groupby(['species','Source']).value.median().groupby('species').median(),'logmm')
 # NHM NLP botanical dimensions kept separate from literature measurements.
 a=pd.read_csv(P/'v200_sources/nhm_github/combined.csv',low_memory=False)
 a['species']=a.taxon.str.replace('_',' ',regex=False).str.extract(r'^([A-Z][a-z]+ [a-z][a-z-]+)',expand=False)
 for axis,dim in [('corolla tube','length'),('petal','width'),('spur','length')]:
  def mm(s):return pd.to_numeric(s.astype(str).str.extract(r'^\s*(\d+(?:\.\d+)?)\s*cm\s*$',expand=False),errors='coerce')*10
  x=mm(a[f'{axis} min. {dim} [cm]']);y=mm(a[f'{axis} max. {dim} [cm]'])
  z=a.assign(value=np.sqrt(x*y).where(x.gt(0)&y.ge(x)&y.le(500)&(y/x).le(10)))
  z=z[z.detected.eq(True)&z.species.notna()&z.value.notna()][['species','value']].drop_duplicates()
  z=z[~z.species.duplicated(keep=False)]
  f['nhm_'+axis.replace(' ','_')]=(z.set_index('species').value,'logmm')
 return f,v10,v12
def gaps(w,s,typ):
 a=w.sa.map(s);b=w.sb.map(s);ok=a.notna()&b.notna()
 if typ=='nominal':return a.ne(b).astype(float).where(ok)
 if typ=='ordinal':return (a-b).abs()
 return (np.log(a)-np.log(b)).abs()
def main():
 n,l,reg=load();F,v10,v12=src()
 d=pd.read_csv(P/'v202_owner/pairs.csv.gz',low_memory=False);d=d[~d.conspecific].copy()
 q=pd.read_csv(P/'v203_owner/assurance_pair_context.csv.gz',low_memory=False)
 for m in ['outer_gap','nearest_island']:d[m]=np.log1p(d[m].clip(lower=0))
 d[['i','j']]=d.island_id.str.split('|',expand=True)
 # Apply identical genus-excluded native background definition to roster and observed pairs.
 t=readtraits()['combined_bag_cross'];binary=singleton(v12,'autonomous_selfing_capacity',{'absent':0,'autonomous':1})
 for k,s in [('continuous_af',t),('categorical_af',binary)]:
  v=context(n,s,k,5,3)
  for w in [d,q]:
   w[k]=(pd.Series(pd.MultiIndex.from_frame(w[['i','genus']]).map(v),index=w.index,dtype=float)+pd.Series(pd.MultiIndex.from_frame(w[['j','genus']]).map(v),index=w.index,dtype=float))/2
 cov={};results={};mom={};support={};export=[]
 def fit(tag,w,ys,terms,inter=(),within=False):
  w=w.dropna(subset=ys+terms)
  support[tag]=sup(w)
  if 'floral_gap' in w:
   g=w.groupby(K).floral_gap.mean();support[tag].update(informative_nonzero_units=int(g.gt(1e-8).sum()),zero_units=int(g.le(1e-8).sum()))
  if not len(w):return
  z=w.groupby(K)[ys+terms].mean().reset_index()
  z=prep_interactions(z,inter);tt=terms+[x[2] for x in inter]
  if within:
   z=z[z.groupby('genus').island_id.transform('size').gt(1)].copy()
   for c in ys+tt:z[c]=z[c]-z.groupby('genus')[c].transform('mean')
  for y in ys:
   k=tag+'/'+y
   if z[y].nunique()<2 or ('floral_gap' in tt and z.floral_gap.nunique()<2):
    results[k]={'status':'constant','support':sup(w)};continue
   r,b=model(z,y,tt,['mean']+tt);results[k]=r
   if b is not None:mom[k]=b
  if ys==Y or ys==A:
   rs=[results[tag+'/'+y] for y in ys]
   if all(x['status']=='fit' for x in rs):
    for t in rs[0]['coefficients']:assert abs(sum(x['coefficients'][t]['beta'] for x in rs))<1e-8
 # Geographic same-species control uses same genus, island pair, at least one
 # focal endpoint observed on both islands; separate per minimum visitor degree.
 panels={}
 for m in (1,2,3):
  z=q[q.degree.ge(m)].copy();co=z[z.conspecific];w=z[~z.conspecific].copy()
  for y in ['guild_change','within_replacement','identity_equal']:
   lut={(r.island_id,r.genus,r.sa):getattr(r,y) for r in co.itertuples()}
   def match(r):
    vals=[lut[k] for k in [(r.island_id,r.genus,r.sa),(r.island_id,r.genus,r.sb)] if k in lut]
    return np.mean(vals) if vals else np.nan
   w[y+'_anchor']=w[y]-w.apply(match,axis=1)
  panels[m]=w
 for k,(s,typ) in F.items():
  d['floral_gap']=gaps(d,s,typ);z=d[d.floral_gap.notna()].copy()
  cov[k]={'type':typ,'source_species':len(s),'native_species':int(s.index.isin(n.species).sum()),'observed_species':int(s.index.isin(l.species).sum()),'strict':sup(z[z.strict]),'all':sup(z),'different_strict':int(z[z.strict].floral_gap.gt(1e-8).sum()),'median_strict':float(z[z.strict].floral_gap.median()) if z.strict.any() else None}
  for label,w in [('strict',z[z.strict]),('all',z)]:
   fit(k+'/'+label+'/base',w,['floral_gap'],BASE)
   fit(k+'/'+label+'/geo',w,['floral_gap'],BASE+GEO)
   fit(k+'/'+label+'/within_genus',w,['floral_gap'],BASE,within=True)
   for af in ('continuous_af','categorical_af'):
    fit(k+'/'+label+'/'+af,w,['floral_gap'],BASE+GEO+[af],[('fd',af,'fd_af')])
  if k.startswith('db10_'):continue
  for m,w0 in panels.items():
   w=w0.copy();w['floral_gap']=gaps(w,s,typ);w=w[w.floral_gap.notna()].copy()
   cov[k]['m'+str(m)]=dict(sup(w),strict_both=int(w.strict.sum()),anchor_pairs=int(w[A[0]].notna().sum()))
   if not len(w):continue
   export.append(w[['island_id','genus','sa','sb','strict','degree','floral_gap']+Y+A].assign(axis=k,m=m))
   for label,ys,ww in [('pool',Y,w),('anchor',A,w.dropna(subset=A))]:
    tag=k+'/m'+str(m)+'/'+label
    tr=BASE+['log_degree','floral_gap']
    fit(tag+'/gap',ww,ys,tr)
    fit(tag+'/fd',ww,ys,tr,[('fd','floral_gap','fd_gap')])
    for af in ('continuous_af','categorical_af'):
     tr2=tr+[af]
     fit(tag+'/'+af,ww,ys,tr2,[('fd',af,'fd_af'),('floral_gap',af,'gap_af')])
     # Same exact pair carrier, identical covariates, different responses.
     same=ww.dropna(subset=ys+tr2)
     fit(tag+'/same_carrier_flower_'+af,same,['floral_gap'],BASE+['log_degree',af],[('fd',af,'fd_af')])
   # Strict endemic pair direct means are descriptive when sparsely supported.
   ww=w[w.strict]
   if len(ww):cov[k]['m'+str(m)]['strict_mean']={c:float(ww[c].mean()) for c in ['floral_gap']+Y}
 # Paired coverage change and common-carrier version consistency.
 diff={}
 for k in TYPES:
  a,typ=F['db10_'+k];b,_=F['db12_'+k]
  x=gaps(d,a,typ);y=gaps(d,b,typ)
  ok=x.notna()&y.notna();diff[k]={'db10_species':len(a),'db12_species':len(b),'new_species':len(b.index.difference(a.index)),'shared_strict':int((d.strict&ok).sum()),'new_strict':int((d.strict&x.isna()&y.notna()).sum()),'changed_strict':int((d.strict&ok&(x-y).abs().gt(1e-8)).sum())}
 if export:pd.concat(export,ignore_index=True).to_csv(O/'observed_trait_pairs.csv.gz',index=False)
 data=dict(coverage=cov,version_diff=diff,support=support,results=results,moments=mom)
 (O/'floral_results.json.gz').write_bytes(gzip.compress(json.dumps(data,allow_nan=False,default=lambda x:x.item(),separators=(',',':')).encode(),mtime=0))
 print('version difference',diff,flush=True);print('fits',len(mom),'attempts',len(results),flush=True)
 for k,r in results.items():
  if r['status']!='fit':continue
  if (('/strict/' in k and ('/geo/' in k or '/continuous_af/' in k)) or ('/m3/' in k and '/anchor/' in k)) and k.startswith(('db12_','literature_tube','nhm_')):
   print(k,r['support'],{a:b for a,b in r['coefficients'].items() if a in ['fd','floral_gap','fd_af','gap_af','fd_gap']},flush=True)
if __name__=='__main__':main()
