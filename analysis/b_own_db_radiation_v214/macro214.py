"""Scale-specific response contrasts on the fixed own-DB congener carrier.
The extant strict-endemic endpoints are proxies; no inference of speciation
rates, reproductive isolation, or pollination effectiveness."""
import pathlib,sys,json,gzip,collections,itertools
import numpy as np,pandas as pd
from scipy.stats import t
from restore214 import P,O,native
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'b_own_db_radiation_v189'))
from pool import pool_context
K=['island_id','genus','block']
AX=['db12_flower_primary_color','db12_floral_symmetry','db12_floral_form','db12_tube_depth_class','db12_flower_size_class']
def support(q):
 return dict(pairs=len(q),units=len(q[K].drop_duplicates()),island_pairs=q.island_id.nunique(),islands=q.island_id.str.split('|').explode().nunique(),genera=q.genus.nunique(),blocks=q.block.nunique(),strict_pairs=int(q.strict.sum()) if 'strict' in q else None)
def profile(w,m,local=False):
 out={}
 for key,x in w.groupby(['island_id','species']):
  z=x[['visitor_key','guild']].drop_duplicates()
  # Ambiguous classifications are unresolved.
  a=z[z.guild.ne('unresolved')];bad=set(a[a.visitor_key.duplicated(False)].visitor_key);a=a[~a.visitor_key.isin(bad)]
  if len(a)<m or len(a)/z.visitor_key.nunique()<.5:continue
  out[key]=(len(a),a.guild.value_counts(normalize=True).to_dict())
 return out
def mix(a,b):
 d=dict(a)
 for k,(n,p) in b.items():
  if k not in d:d[k]=(n,p);continue
  m,q=d[k];d[k]=((n+m)/2,{g:(p.get(g,0)+q.get(g,0))/2 for g in p.keys()|q.keys()})
 return d
def hell(a,b):return .5*sum((np.sqrt(a.get(k,0))-np.sqrt(b.get(k,0)))**2 for k in a.keys()|b.keys())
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
def source_context(n,l,reg):
 c=pool_context(n,l,reg);c=c[c.plants.ge(5)&c.genera.ge(3)&c.visitors.ge(8)&c.links.ge(10)&c.pool_classified.ge(.5)].copy()
 c['fd']=1-c.pool_simp
 return c.set_index(['island_id','genus'])[['fd','pool_log_visitors','pool_coverage','pool_classified']].to_dict('index')
def main():
 n=native(P);l=pd.read_csv(O/'named214.csv.gz',keep_default_na=False);reg=json.loads((O/'registry214.json').read_text());l['guild']=l.visitor_key.map(reg).fillna('unresolved')
 raw=pd.read_csv(O/'tropical_local.csv.gz',keep_default_na=False)
 cx=source_context(n,l,reg)
 # Alternative independent FD uses ONLY the study's whole-visitor pool, not
 # anonymous identities added to an existing species-richness denominator.
 sr=raw.copy();sr['study']=sr.study.astype(str)
 rc=sr[['visitor_key','guild']].drop_duplicates();rc=rc[rc.guild.ne('unresolved')];rc=rc[~rc.visitor_key.duplicated(False)].set_index('visitor_key').guild.to_dict()
 sx=source_context(n,sr,rc)
 # Frozen v211 within and v213 cross-island; align geometry, never combine rows twice.
 c=pd.read_csv(P/'restore_v211/v211_owner/macro_context_updated.csv.gz',low_memory=False);c=c[c.between.eq(0)].copy()
 b=pd.read_csv(P/'restore_v213/paired.csv.gz',low_memory=False);b=b.rename(columns={'ia':'i','ib':'j'});b['between']=1
 co=['area','fragment','climate_heterogeneity','outer_gap','nearest_island']
 for k in co:b[k]=b['new_'+k]
 keep=['island_id','genus','block','origin','sa','sb','i','j','between','conspecific','strict','disjoint','climate_res','log_cells','log_distance','phylo_strict','patristic']+co+AX
 q=pd.concat([c[keep],b[keep]],ignore_index=True);q=q[~q.conspecific&q.origin.isin(['oceanic','continental'])].copy()
 assert not q.duplicated(['island_id','sa','sb']).any()
 q['floral_axes']=q[AX].notna().sum(axis=1);q['flower']=q[AX].mean(axis=1);q.loc[q.floral_axes.lt(2),'flower']=np.nan
 q['strict_geo']=q.strict.astype(float);q['disjoint_geo']=q.disjoint.astype(float);q['oceanic']=q.origin.eq('oceanic').astype(float)
 # Exact status ledger, not inferred from local visitation. 
 st=pd.read_csv(P/'chapter1_status_flora.csv.gz',usecols=['island_id','accepted_species','origin_status','endemic_status']).rename(columns={'accepted_species':'species'})
 ranges=st[st.origin_status.eq('native')].groupby('species').island_id.nunique()
 st=st[st.origin_status.eq('native')&st.endemic_status.isin(['endemic','nonendemic'])].drop_duplicates(['island_id','species'])
 st['strict']=st.endemic_status.eq('endemic')&st.species.map(ranges).eq(1);status=st.set_index(['island_id','species']).strict.to_dict()
 # earlier v211 mixed-source results retained as a separate baseline panel, not used to fill any new outcome.
 old=pd.read_csv(P/'restore_v211/v211_owner/direct/pairs_m1.csv.gz',low_memory=False)
 old=old[~old.conspecific][['island_id','sa','sb','guild_expanded','degree_expanded']].drop_duplicates(['island_id','sa','sb'])
 q=q.merge(old,on=['island_id','sa','sb'],how='left',validate='one_to_one')
 ctxrows=[]
 for r in q.itertuples(index=False):
  a,b=(r.i,r.genus),(r.j,r.genus);d={}
  for p,cc in [('',cx),('survey_',sx)]:
   if a in cc and b in cc:
    for k in cc[a]:d[p+k]=(cc[a][k]+cc[b][k])/2
  ctxrows.append(d)
 q=pd.concat([q.reset_index(drop=True),pd.DataFrame(ctxrows)],axis=1)
 for k in ['survey_fd','survey_pool_log_visitors']:
  if k not in q:q[k]=np.nan
 q['fd_between']=q.fd*q.between
 models={};moments={};counts={};counts['frozen_carrier']=support(q);fits={}
 terms=['fd','pool_log_visitors','log_degree','area','outer_gap','nearest_island','fragment','climate_heterogeneity']
 def fit(tag,w,ys,tt):
  z=w.dropna(subset=ys+tt);counts[tag]=support(z);a,mm=fit_multi(z,ys,tt,['fd','fragment','climate_heterogeneity','fd_between','survey_fd'])
  models[tag]=a
  if mm is not None:moments[tag]=mm
 # Broad flower-only carrier: independent nonfocal measured FD, no requirement of
 # observed visitation by both focal species. This is a separate estimand.
 for origin in ['all','oceanic']:
  z=q if origin=='all' else q[q.origin.eq(origin)]
  for scale,u in [('within',z[z.between.eq(0)]),('between',z[z.between.eq(1)]),('pooled',z)]:
   tt=['fd','pool_log_visitors','pool_coverage','area','outer_gap','nearest_island','fragment','climate_heterogeneity']+(['log_distance'] if scale=='between' else ['log_distance','between','fd_between'] if scale=='pooled' else [])+(['oceanic'] if origin=='all' else [])
   for y in ['flower']+AX:
    for g in ['strict_geo']+(['disjoint_geo'] if scale=='between' else []):
     fit('broad_flower/'+origin+'/'+scale+'/'+g+'/'+y,u,[g,y],tt)
     fit('broad_flower/'+origin+'/'+scale+'/'+g+'/'+y+'/climate',u,[g,y,'climate_res'],tt+['log_cells'])
 # Full same measured-species lineage carrier from v211 independently of
 # focal visitor coverage. Compare strict endemic counts and floral gaps.
 a=pd.read_csv(P/'restore_v211/v211_owner/lineage_carrier.csv.gz',low_memory=False)
 a=a[a.gate.eq('standard')&a.scope.eq('native')&a.axis.isin(AX)].copy()
 for k in ['fd','pool_log_visitors','pool_coverage']:
  a[k]=[cx.get((i,g),{}).get(k,np.nan) for i,g in zip(a.island_id,a.genus)]
 a['oceanic']=a.origin.eq('oceanic').astype(float)
 for ax,v in a.groupby('axis'):
  for origin in ['all','oceanic']:
   w=v if origin=='all' else v[v.origin.eq('oceanic')]
   tt=['fd','pool_log_visitors','pool_coverage','log_n','area','outer_gap','nearest_island','fragment','climate_heterogeneity']+(['oceanic'] if origin=='all' else [])
   fit('broad_lineage/'+origin+'/'+ax,w,['log_strict',ax],tt)
   fit('broad_lineage/'+origin+'/'+ax+'/climate',w,['log_strict',ax,'climate_res'],tt+['log_cells'])
 for m in [1,2,3]:
  p0=profile(l,m);ps=profile(raw,m,True);pe=mix(p0,ps)
  counts['profiles_m'+str(m)]={'named':len(p0),'source_local':len(ps),'source_new_to_named':len(set(ps)-set(p0)),'mixed':len(pe)}
  data=[]
  for r in q.itertuples(index=False):
   a,b=(r.i,r.sa),(r.j,r.sb);d={}
   for mode,p in [('named',p0),('mixed',pe),('survey',ps)]:
    if a in p and b in p:
     k,h=p[a];j,g=p[b];d[mode+'_guild']=hell(h,g);d[mode+'_log_degree']=np.log1p(min(k,j))
   data.append(d)
  w0=pd.concat([q,pd.DataFrame(data)],axis=1)
  for tag in ['named','mixed','survey']:
   for k in ['guild','log_degree']:
    if tag+'_'+k not in w0:w0[tag+'_'+k]=np.nan
  if m==2:w0.to_csv(O/'pairs214_m2.csv.gz',index=False)
  for mode in ['named','mixed','survey']+(['prior_expanded'] if m==1 else []):
   w=w0.copy()
   w['guild']=w.guild_expanded if mode=='prior_expanded' else w[mode+'_guild']
   w['log_degree']=w.degree_expanded if mode=='prior_expanded' else w[mode+'_log_degree']
   # primary all different congeners; strict and geographic disjoint alternatives.
   for origin in ['all','oceanic']:
    z=w if origin=='all' else w[w.origin.eq(origin)]
    for scale,u in [('within',z[z.between.eq(0)]),('between',z[z.between.eq(1)]),('pooled',z)]:
     tt=terms+(['log_distance'] if scale=='between' else ['log_distance','between','fd_between'] if scale=='pooled' else [])+(['oceanic'] if origin=='all' else [])
     base=f'm{m}/{mode}/{origin}/{scale}'
     for endpoint in ['strict_geo']+(['disjoint_geo'] if scale=='between' else []):
      for ys,name in [([endpoint,'guild'],'guild'),([endpoint,'flower'],'flower'),([endpoint,'guild','flower'],'joint'),([endpoint,'guild','flower','climate_res'],'joint_climate')]:
       # Flower-only still requires observed focal visitation profiles (degree in terms).
       fit(base+'/'+endpoint+'/'+name,u,ys,tt+(['log_cells'] if name=='joint_climate' else []))
       if name in ['guild','joint']:fit(base+'/'+endpoint+'/'+name+'_reduced',u,ys,['fd','pool_log_visitors','log_degree','fragment','climate_heterogeneity']+(['log_distance'] if scale=='between' else ['between','fd_between','log_distance'] if scale=='pooled' else [])+(['oceanic'] if origin=='all' else []))
     if scale=='between':
      # Conditioning on strict endemic pairs quantifies divergence, not incidence.
      fit(base+'/strict_divergence',u[u.strict],['guild','flower'],tt)
      fit(base+'/molecular_divergence',u[u.phylo_strict.eq(True)],['guild','flower'],tt)
     if scale=='within':
      # Same complete-clique measured endpoint species set; compare actual strict counts
      # with mean guild and floral distance, and account for observed species count.
      for mode_clique,cols in [('guild',['guild']),('joint',['guild','flower'])]:
       rr=[]
       for (i,ge,bl),v in u.dropna(subset=cols+tt).groupby(K):
        spp=set(v.sa)|set(v.sb)
        if len(v)!=len(spp)*(len(spp)-1)//2 or any((v.i.iloc[0],s) not in status for s in spp):continue
        r={k:float(v[k].mean()) for k in cols+tt}
        r.update(island_id=i,genus=ge,block=bl,log_n=np.log1p(len(spp)),log_strict=np.log1p(sum(status[v.i.iloc[0],s] for s in spp)),strict_n=sum(status[v.i.iloc[0],s] for s in spp),measured_n=len(spp));rr.append(r)
       if rr:
        rr=pd.DataFrame(rr);fit(base+'/within_lineage_'+mode_clique,rr,['log_strict']+cols,tt+['log_n'])
     if mode=='survey' and scale!='pooled':
      fit(base+'/source_context',u,['strict_geo','guild','flower'],['survey_fd','survey_pool_log_visitors','log_degree','fragment','climate_heterogeneity']+(['log_distance'] if scale=='between' else []))
  print('finished threshold',m,'models',len(models),'fit',len(moments),counts['profiles_m'+str(m)],flush=True)
 out={'coverage':counts,'results':models,'moment_count':len(moments),'attempted':len(models)}
 (O/'macro214.json.gz').write_bytes(gzip.compress(json.dumps(out,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 (O/'moments214.json.gz').write_bytes(gzip.compress(json.dumps(moments,allow_nan=False,separators=(',',':')).encode(),mtime=0))
 print('completed',len(moments),len(models),flush=True)
if __name__=='__main__':main()
