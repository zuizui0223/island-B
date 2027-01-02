"""Dated sampled branching density and BM / fixed-alpha OU diffusion estimates.
Estimates describe sampled extant island taxa; not an in-situ birth-death fit."""
from pathlib import Path
import sys,io,zipfile,json,hashlib,collections,math,itertools
import numpy as np,pandas as pd
from scipy.linalg import cho_factor,cho_solve
from cryptography.hazmat.primitives import serialization,hashes
from cryptography.hazmat.primitives.asymmetric import padding
from cryptography.hazmat.primitives.ciphers.aead import AESGCM
from tree221 import Tree
P=Path('private_inputs');O=P/'v221_owner';H=Path(__file__).resolve().parent
sys.path.insert(0,str(H.parent/'b_own_db_radiation_v216'))
from traits216 import trait_maps
ENV=['clim1','clim4','clim12','clim15'];G=['bombus','non_bombus_bees','diptera','lepidoptera','beetle','nonbee_hymenoptera','flower_visiting_birds','flower_visiting_bats','mammal']
def getclim():
 with zipfile.ZipFile(P/'v157_centroid_sealed.zip') as z:
  raw=z.read('derived_centroids.sealed');rr=json.loads(z.read('centroid_receipt.json'))
 magic=b'B148SEAL1';assert raw[:9]==magic;l=int.from_bytes(raw[9:11],'big');w=raw[11:11+l];a=11+l
 k=serialization.load_pem_private_key((P/'key.pem').read_bytes(),None);dek=k.decrypt(w,padding.OAEP(mgf=padding.MGF1(algorithm=hashes.SHA256()),algorithm=hashes.SHA256(),label=magic))
 v=AESGCM(dek).decrypt(raw[a:a+12],raw[a+12:],magic+w)
 with zipfile.ZipFile(io.BytesIO(v)) as z:
  assert json.loads(z.read('receipt.json'))==rr
  q=[pd.read_csv(z.open(f'climate_{u}.csv'),low_memory=False) for u in [500,1000]]
 a,b=[x for x in rr['panels'] if x['name']=='climate']
 for e in ENV:q[1][e]=(q[1][e]*b['sd'][e]+b['mean'][e]-a['mean'][e])/a['sd'][e]
 ras=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz').set_index('island_id')
 for j,d in enumerate(q):
  d=d[d.n_cells.ge(3)].copy()
  for e in ENV:
   d[e+'_res']=d[e]-(d.island_id.map(ras[e.replace('clim','bio')+'_mean'])-a['mean'][e])/a['sd'][e]
  d['gate500']=j==0;q[j]=d
 both=pd.concat(q).drop_duplicates(['island_id','species'])
 return q[0],both
def pool(w):
 v=w[['visitor_key','guild']].drop_duplicates()
 if len(v)<8 or w.genus.nunique()<3 or w.species.nunique()<5 or len(w)<10:return (np.nan,np.nan,np.nan)
 n=len(v);x=v.guild.value_counts().to_numpy()
 return 1-sum(x*(x-1))/(n*(n-1)),np.log1p(n),np.log1p(len(w))
def glim(V,X):
 # GLS rate, with an intercept; residual degrees of freedom n−1.
 n=len(V);one=np.ones(n);L=cho_factor(V,lower=True,check_finite=False)
 oi=cho_solve(L,one,check_finite=False);u=cho_solve(L,X,check_finite=False)
 mu=(oi@X)/(one@oi);R=X-mu
 r=cho_solve(L,R,check_finite=False)
 ss=np.maximum(0,np.sum(R*r,axis=0))/(n-1)
 return float(ss.mean())
def fm(C,D,X):
 if not np.isfinite(X).all():return None
 out={}
 try:
  # BM, and root-fixed OU with preassigned half-life in Myr (not estimated optimum).
  out['BM']=glim(C,X)
  for h in [3.,10.,30.]:
   a=np.log(2)/h;V=np.exp(-a*D)*(-np.expm1(-2*a*C))/(2*a)
   out['OU'+str(int(h))]=glim(V,X)
 except (np.linalg.LinAlgError,ValueError,FloatingPointError):return None
 return out
def geo_data():
 g=pd.read_csv(P/'restore_v207/origin_crosswalk.csv').drop_duplicates('island_id');g=g[g.origin.notna()&g.archipelago.notna()&g.strict_area.eq(1)].copy()
 g['ori']=np.where(g.origin.eq('oceanic'),'oceanic','continental');g['reg']=g.archipelago+'|'+g.ori
 x=pd.read_csv(P/'corrected_geo.csv',usecols=['island_id','area_km2','island_latitude','island_longitude','distance_to_continent_km'])
 t=pd.read_csv(P/'island_raster_metrics_v1461.csv.gz');v=np.log1p(t[['bio1_var','bio4_var','bio12_var','bio15_var']].clip(lower=0));t['het']=((v-v.mean())/v.std()).mean(axis=1,skipna=False)
 g=g.merge(x,on='island_id',validate='one_to_one').merge(t[['island_id','frag250','frag500','het','elev_p10','elev_p90']],on='island_id',how='left',validate='one_to_one')
 g['area']=np.log1p(g.area_km2);g['outer']=np.log1p(g.distance_to_continent_km);g['relief']=np.log1p((g.elev_p90-g.elev_p10).clip(lower=0));g['abs_lat']=abs(g.island_latitude)/90.
 def hav(a,b):
  p,q=np.radians([a.island_latitude,b.island_latitude]);d=np.radians(b.island_longitude-a.island_longitude)
  return 6371*2*np.arcsin(min(1,np.sqrt(np.sin((p-q)/2)**2+np.cos(p)*np.cos(q)*np.sin(d/2)**2)))
 g['nearest']=np.nan;arch=[]
 for reg,w in g.groupby('reg'):
  rows=list(w.itertuples());dist=np.zeros((len(w),len(w)))
  for i,j in itertools.combinations(range(len(w)),2):dist[i,j]=dist[j,i]=hav(rows[i],rows[j])
  if len(w)>1:
   np.fill_diagonal(dist,np.inf);g.loc[w.index,'nearest']=np.log1p(dist.min(axis=1));md=np.log1p(dist[np.triu_indices(len(w),1)]).mean()
  else:md=np.nan
  arch.append({'reg':reg,'block':w.archipelago.iloc[0],'origin':w.ori.iloc[0],'area':np.log1p(w.area_km2.sum()),'outer':w.outer.mean(),'frag250':w.frag250.mean(),'frag500':w.frag500.mean(),'het':w.het.mean(),'relief':w.relief.mean(),'abs_lat':w.abs_lat.mean(),'nearest':md,'n_islands':len(w)})
 return g,pd.DataFrame(arch)
def main():
 n0=pd.read_csv(P/'v216_owner/native216.csv.gz').drop_duplicates(['island_id','species'])
 g,ag=geo_data();n=n0.merge(g[['island_id','archipelago','ori','reg']],on='island_id',validate='many_to_one')
 g=g[g.island_id.isin(n.island_id)].copy()
 c500,c1000=getclim();m,_,tr=trait_maps();a=['flower_primary_color','floral_symmetry'];sig={s:tuple(m[k][s] for k in a) for s in set(m[a[0]])&set(m[a[1]])}
 l=pd.read_csv(P/'v216_owner/named216.csv.gz');l=l[l.island_id.isin(g.island_id)&l.guild.isin(G)][['island_id','genus','species','visitor_key','guild']].drop_duplicates()
 bad=l[['visitor_key','guild']].drop_duplicates();bad=set(bad[bad.visitor_key.duplicated(False)].visitor_key);l=l[~l.visitor_key.isin(bad)]
 l=l.merge(g[['island_id','reg']],on='island_id',validate='many_to_one')
 piv=l.groupby(['island_id','species','guild']).visitor_key.nunique().unstack(fill_value=0).reindex(columns=G,fill_value=0);degree=piv.sum(axis=1);piv=piv.div(degree,axis=0).reset_index();piv['degree']=degree.to_numpy()
 GG=['g_'+k for k in G];piv=piv.rename(columns=dict(zip(G,GG)))
 n=n.merge(piv,on=['island_id','species'],how='left',validate='one_to_one')
 ctx={}
 for key,loc in [('island_id',l),('reg',l)]:
  ng=n.groupby(key).genus.unique().to_dict()
  for i,w in loc.groupby(key):
   vv=w[['genus','visitor_key','guild']].drop_duplicates()
   v0=vv[['visitor_key','guild']].drop_duplicates();cc=v0.guild.value_counts().reindex(G,fill_value=0).to_numpy();N=len(v0)
   unique=vv[~vv.visitor_key.duplicated(False)]
   exc={gen:x.guild.value_counts().reindex(G,fill_value=0).to_numpy() for gen,x in unique.groupby('genus')}
   spp=w.groupby('genus').species.nunique().to_dict();lc=w.groupby('genus').size().to_dict()
   S=w.species.nunique();J=w.genus.nunique();L=len(w);zero=np.zeros(len(G))
   for genus in ng.get(i,[]):
    ct=cc-exc.get(genus,zero);tot=int(ct.sum());li=L-lc.get(genus,0)
    if tot>=8 and S-spp.get(genus,0)>=5 and J-int(genus in spp)>=3 and li>=10:
     ctx[key,i,genus]=(1-float(np.sum(ct*(ct-1)))/(tot*(tot-1)),float(np.log1p(tot)),float(np.log1p(li)))
 ge=g.set_index('island_id');ae=ag.set_index('reg');treeinfo={};rows=[];pairs=[]
 basekeys=['area','outer','frag250','frag500','het','relief','abs_lat','nearest']
 # species-level attributes are preselected before reading response distances
 for tp in ['GBOTB','GBMB']:
  tree=Tree(P/'v221_trees'/f'{tp}.tre');treeinfo[tp]=dict(tree.info,full_native_matched_species=int(n0[n0.species.isin(tree.tips)].species.nunique()),full_native_matched_incidences=int(n0.species.isin(tree.tips).sum()),crosswalk_matched_species=int(n[n.species.isin(tree.tips)].species.nunique()))
  print(tp,treeinfo[tp],flush=True)
  for ctag,c in [('500',c500),('1000',c1000)]:
   # 1000 panel is expanded coverage; 500 primary. Visitation-only panel independent of climate.
   d=n[n.species.isin(tree.tips)&n.status_known].merge(c[['island_id','species','n_cells']+ENV+[e+'_res' for e in ENV]],on=['island_id','species'],how='left',validate='one_to_one')
   for scale,key in [('island','island_id'),('arch','reg')]:
    if scale=='island':v=d
    else:
     # Equal island weighting per species. Preserve raw mean and residual means; no imputation.
     # Guild profile: mean of observed normalized species × island profiles, not abundance.
     v=d.groupby([key,'genus','species'],as_index=False).agg({**{a:'mean' for a in ENV+[e+'_res' for e in ENV]+GG+['n_cells']},'degree':'min','strict':'max','island_id':'nunique'})
    groups=v.groupby([key,'genus'],sort=False)
    for (u,genus),z in groups:
     if len(z)<3:continue
     geom=ge.loc[u] if scale=='island' else ae.loc[u]
     origin=geom.ori if scale=='island' else geom.origin;block=geom.archipelago if scale=='island' else geom.block
     if scale=='arch' and geom.n_islands<2:continue
     cov={key0:float(geom[key0]) for key0 in basekeys}
     fd,rich,links=ctx.get((key,u,genus),(np.nan,np.nan,np.nan))
     for panel in ['climate','guild','joint','joint2','flower']:
      # guild-only redundant for second climate gate
      if ctag=='1000' and panel=='guild':continue
      if panel in ['climate','joint','joint2','flower']:w=z.dropna(subset=[e+'_res' for e in ENV])
      else:w=z
      if panel in ['guild','joint','joint2']:w=w[w.degree.ge(2 if panel in ('guild','joint2') else 1)].dropna(subset=GG)
      if panel=='flower':w=w[w.species.isin(sig)]
      if len(w)<3:continue
      sp=w.species.tolist();ids,K,D=tree.matrix(sp);nsp=len(sp);off=np.triu_indices(nsp,1);crown=int(K[off][np.argmin(tree.dep[K[off]])]);C=tree.dep[K]-tree.dep[crown]
      C=np.maximum(C,0);age=float(np.mean(tree.dep[ids])-tree.dep[crown]);pdlen=float(np.sum(D[np.arange(nsp),np.roll(np.arange(nsp),1)])/2) # corrected using preorder tip order below
      order=np.argsort(ids);pdlen=float(np.sum(D[order,np.roll(order,1)])/2)
      if age<=.001 or pdlen<=.001 or np.min(D[off])<=1e-7 or np.ptp(tree.dep[ids])>.01:continue
      events=len(np.unique(K[off]));s=w.strict.to_numpy(bool);E=K[np.ix_(s,s)] if s.sum()>1 else np.empty((0,0),int)
      ev=len(np.unique(E[np.triu_indices(len(E),1)])) if len(E)>1 else 0
      r={'tree':tp,'gate':ctag,'scale':scale,'panel':panel,'i':u,'j':u,'pair':u,'genus':genus,'block':block,'origin':origin,'n':nsp,'roster':len(z),'coverage':nsp/len(z),'age':age,'PD':pdlen,'events':events,'strict_events':ev,'strict_n':int(s.sum()),'branch':events/pdlen,'strict_branch':ev/pdlen,'strict_frac':float(s.mean()),'fd':fd,'poolrich':rich,'poollinks':links,**cov}
      if panel in ('climate','joint','joint2','flower'):
       X=w[[e+'_res' for e in ENV]].to_numpy();f=fm(C,D,X)
       if f is None:continue
       r.update({'clim_'+k:v for k,v in f.items()});r['cells']=float(np.log1p(w.n_cells).mean());r['clim_disp']=float(np.mean(np.sum((X[:,None]-X[None,:])**2,axis=2)[off])/len(ENV))
      if panel in ('guild','joint','joint2'):
       X=np.sqrt(w[GG].to_numpy());f=fm(C,D,X)
       if f is None:continue
       r.update({'guild_'+k:v for k,v in f.items()});r['degree']=float(np.log1p(w.degree).mean());r['guild_disp']=float(np.mean(np.sum((X[:,None]-X[None,:])**2,axis=2)[off]))
      if panel=='flower':
       def gap(a,b):
        return np.mean([1-len(set(x.split('|'))&set(y.split('|')))/len(set(x.split('|'))|set(y.split('|'))) for x,y in zip(a,b)])
       f=np.array([gap(sig[sp[a]],sig[sp[b]]) for a,b in zip(*off)]);r['flower_disp']=float(f.mean());r['flower_change_per_time']=float(f.sum()/np.sum(D[off]))
      rows.append(r)
    print(tp,ctag,scale,len(rows),flush=True)
  # exact divergence ages for existing B v216 pair carriers (no structural extrapolation)
  for panel,f in [('broad','carrier_broad_updated.csv.gz'),('direct','carrier_expanded.csv.gz')]:
   w=pd.read_csv(P/'v216_owner'/f,low_memory=False);w=w[~w.conspecific&w.sa.isin(tree.tips)&w.sb.isin(tree.tips)].copy();age,sister=tree.pairage(w.sa,w.sb);w['tree_age']=age;w['actual_tree_sister']=sister;w=w[w.tree_age.gt(.001)];w['tree']=tp;w['panel']=panel
   pairs.append(w)
   print(tp,panel,'dated pairs',len(w),'sister pairs',w.actual_tree_sister.sum(),flush=True)
 d=pd.DataFrame(rows);d.to_csv(O/'rates221.csv.gz',index=False)
 p=pd.concat(pairs,ignore_index=True);p.to_csv(O/'pairs221.csv.gz',index=False)
 receipt={'trees':treeinfo,'crosswalk_islands':int(n.island_id.nunique()),'crosswalk_species':int(n.species.nunique()),'climate_500_centroids_3cells':int(len(c500)),'climate_1000_union_centroids_3cells':int(len(c1000)),'rate_rows':len(d),'dated_pair_rows':len(p),'source':'Smith & Brown 2018 GBOTB & GBMB authors v0.1.zip; v157 climate centroid; v216 native, visitor and floral carrier; v207 geo; v146.1 terrain'}
 (O/'receipt221.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
if __name__=='__main__':main()
