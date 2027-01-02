"""B: trait–visitor coupling, compared within/between islands; no inferred pollen flow.
Direct congener carrier (v224), and independent same-study whole-community carrier.
Genome-tree age, degree, independently observed non-focal visitor opportunity.
"""
from pathlib import Path
import sys,itertools,hashlib,json,gzip
from functools import lru_cache
import numpy as np,pandas as pd
from scipy.stats import t
H=Path(__file__).resolve().parent;P=Path('private_inputs');O=P/'v225_owner';O.mkdir(exist_ok=True)
for v in ['224','221','220','216']:sys.path.insert(0,str(H.parent/f'b_own_db_radiation_v{v}'))
from model224 import G,esqrt,hell
from rates221 import geo_data
from model220 import fit,summary
from tree221 import Tree
from traits216 import trait_maps,attach

def community(m,mnum):
 g,_=geo_data();geo=g.set_index('island_id'); tree=Tree(P/'v221_trees/GBOTB.tre')
 n=pd.read_csv(P/'v216_owner/native216.csv.gz')
 z=pd.read_csv(P/'v216_owner/named216.csv.gz')
 z=z[z.island_id.isin(geo.index)&z.guild.isin(G)].merge(n[['island_id','species','status_known','strict']],on=['island_id','species'],validate='many_to_one')
 bad=z[['visitor_key','guild']].drop_duplicates();z=z[~z.visitor_key.isin(set(bad[bad.visitor_key.duplicated(False)].visitor_key))]
 z=z[['island_id','study','species','genus','visitor_key','guild','status_known','strict']].drop_duplicates()
 vmap=z[['visitor_key','guild']].drop_duplicates().set_index('visitor_key').guild.to_dict()
 # Study-by-island sampling units. Include native profiles of known or unknown
 # endemic status for floral/visitor comparisons; endemic flags are not needed.
 ns={};profiles={};raws={}
 for (i,stud),w in z.groupby(['island_id','study']):
  if w.genus.nunique()<5 or w.species.nunique()<7 or w.visitor_key.nunique()<8:continue
  key=(i,stud);raws[key]=w
  rr={}
  for s,u in w.groupby('species'):
   v=set(u.visitor_key)
   if len(v)<2 or s not in tree.tips:continue
   c=u.guild.value_counts().reindex(G,fill_value=0).to_numpy()/len(v)
   rr[s]=(v,c,u.genus.iloc[0],bool(u.strict.iloc[0]),bool(u.status_known.iloc[0]))
  if len(rr)>=2:profiles[key]=rr
 @lru_cache(maxsize=35000)
 def pool(key,a,b):
  w=raws[key];w=w[~w.genus.isin([a,b])]
  if w.genus.nunique()<3 or w.species.nunique()<5 or len(w)<10:return None
  q=w[['visitor_key','guild']].drop_duplicates()
  if len(q)<8:return None
  c=q.guild.value_counts().reindex(G,fill_value=0).to_numpy();vv=frozenset(q.visitor_key);N=len(vv)
  return (vv,tuple(c),1-np.sum(c*(c-1))/(N*(N-1)),np.log1p(N))
 @lru_cache(maxsize=200000)
 def E(c,d):
  return esqrt(c,d)
 groups={}
 for i,stud in profiles:
  groups.setdefault((geo.loc[i].reg,stud),[]).append(i)
 rows=[]
 for (_,stud),islands in groups.items():
  for i,j in itertools.combinations_with_replacement(sorted(islands),2):
   a,b=profiles[i,stud],profiles[j,stud];g1,g2=geo.loc[i],geo.loc[j]
   lat1,lat2=np.radians([g1.island_latitude,g2.island_latitude]);dlon=np.radians(g2.island_longitude-g1.island_longitude)
   dist=6371*2*np.arcsin(min(1,np.sqrt(np.sin((lat1-lat2)/2)**2+np.cos(lat1)*np.cos(lat2)*np.sin(dlon/2)**2)))
   cons=all(t=='oceanic' for t in [g1.origin_gift,g2.origin_gift,g1.origin_manual,g2.origin_manual])
   pairs=itertools.combinations(sorted(a),2) if i==j else itertools.product(sorted(a),sorted(b))
   for s,u in pairs:
    if s==u:continue
    va,ca,ga,sa,ka=a[s];vb,cb,gb,sb,kb=b[u]
    da,db=len(va),len(vb);gg=tuple(sorted([ga,gb]));p=pool((i,stud),*gg);q=pool((j,stud),*gg)
    if p is None or q is None or da>len(p[0]) or db>len(q[0]):continue
    sh=len(va&vb);id0=1-2*sh/(da+db);nullid=1-2*len(p[0]&q[0])*(da/len(p[0]))*(db/len(q[0]))/(da+db)
    gv=hell(ca,cb);ng=1-np.dot(E(p[1],da),E(q[1],db))
    rows.append(dict(i=i,j=j,pair=i+'|'+j,block=g1.archipelago,origin=g1.ori,consensus=cons,study=stud,genus='|'.join(gg),sa=s,sb=u,between=i!=j,congener=ga==gb,min_degree=min(da,db),degree=np.log1p(min(da,db)),imbalance=abs(np.log1p(da)-np.log1p(db)),shared=int(sh>0),shared_n=sh,identity=id0,null_identity=nullid,identity_excess=id0-nullid,guild=gv,null_guild=ng,excess=gv-ng,fd=(p[2]+q[2])/2,poolrich=(p[3]+q[3])/2,area=(g1.area+g2.area)/2,outer=(g1.outer+g2.outer)/2,frag250=(g1.frag250+g2.frag250)/2,het=(g1.het+g2.het)/2,dist=np.log1p(dist),strict=float(sa and sb) if ka and kb else np.nan))
 d=pd.DataFrame(rows)
 d['age'],d['sister']=tree.pairage(d.sa,d.sb);d=d[d.age.gt(.001)].copy();d['logage']=np.log(d.age)
 d=attach(d,m,mnum);d.to_csv(O/'community225.csv.gz',index=False)
 print('community',len(d),d.study.nunique(),d.block.nunique(),flush=True)
 return d

def run():
 m,mnum,tr=trait_maps()
 a=attach(pd.read_csv(P/'v224_owner/pairs224.csv.gz'),m,mnum)
 a=a[a.min_degree.ge(2)&a.excess.notna()].copy()
 a['shared']=(a.identity.lt(1)).astype(int)
 a.to_csv(O/'congener225.csv.gz',index=False)
 c=community(m,mnum) if not (O/'community225.csv.gz').exists() else pd.read_csv(O/'community225.csv.gz',low_memory=False)
 mods={};mom={};des={};dm={};receipts={}
 def describe(k,w,ys):
  w=w.dropna(subset=ys)
  if w.empty:return
  q=w.groupby(['block','genus','pair','i','j'],as_index=False)[ys].mean()
  ans=summary(q,ys);ans['rows']=len(w);ans['species']=len(set(w.sa)|set(w.sb));ans['study_n']=int(w.study.nunique()) if 'study' in w else None
  des[k]=ans;u=q.groupby(['block','pair'])[ys].mean().groupby('block').mean()
  dm[k]={y:{'n':len(u),'sum':float(u[y].sum()),'sum2':float(np.dot(u[y],u[y])),'positive':int((u[y]>0).sum()),'target':ans['values'][y]} for y in ys}
 def add(k,w,ys,xs,inter=[],fixed=False):
  q=w.dropna(subset=ys+xs).copy()
  # For community analyses regress within each observed source × island pair,
  # then combine network-level coefficients separately below; for congener
  # comparisons weighted exact lineage × island pairs, archipelago/genera.
  q=q.groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys+xs].mean()
  r,mm=fit(q,ys,xs,inter,'pair',within=fixed);mods[k]=r
  if mm:mom[k]=mm
 axes=['color_symmetry','morphology','floral_any','v17_flower_primary_color','v17_floral_symmetry','v17_floral_form','v17_tube_depth_class','v17_flower_size_class','v17_inflorescence_display']
 # Pair outcome: opportunity-adjusted visitation disparity, not realized pollen flow.
 # Color/symmetry is the fixed complete-case primary; others separate sensitivities.
 for origin,z in [('all',a),('consensus',a[a.consensus])]:
  for scale,w in [('within',z[~z.between]),('between',z[z.between])]:
   k=f'congener/{origin}/{scale}';receipts[k]={'n':len(w),'blocks':int(w.block.nunique()),'pairs':int(w.pair.nunique()),'islands':len(set(w.i)|set(w.j))}
   for trait in axes:
    v=w.dropna(subset=[trait]).copy()
    # A direct coexistence of floral divergence and shared observed visitors.
    for lab,q in [('same',v[v[trait].eq(0)]),('different',v[v[trait].gt(0)])]:
     describe(k+'/'+trait+'/'+lab,q,[trait,'shared','identity','guild','identity_excess','excess'])
    xs=[trait,'fd','poolrich','logage','degree','imbalance','area','outer','frag250','het']+(['dist','poolgap'] if scale=='between' else [])+(['oceanic'] if origin=='all' else [])
    v['oceanic']=v.origin.eq('oceanic').astype(float)
    add(k+'/'+trait+'/full',v,['identity_excess','excess'],xs)
    add(k+'/'+trait+'/reduced',v,['identity_excess','excess'],[trait,'fd','logage','degree']+(['dist'] if scale=='between' else []))
    if trait=='color_symmetry':
     add(k+'/'+trait+'/moderation',v,['identity_excess','excess'],[trait,'fd','logage','degree']+(['dist'] if scale=='between' else []),[(trait,'fd')])
   if scale=='between':
    q=w[w.strict.eq(1)&w.disjoint.eq(1)]
    describe(k+'/exclusive_endemic',q,['shared','guild','identity','identity_excess','excess'])
    describe(k+'/exclusive_endemic_both_color_symmetry',q,['color_symmetry','shared','identity_excess','excess'])
 # Community: each source × island-pair is an independent ecological sampling
 # unit for fitting, then weighted equally by island pair and archipelago.
 # Fit raw bounded response differences per unit. A standardized floral
 # contrast is 0→1 for categorical composite; age is log Myr.
 slopes=[]
 for scope,z in [('community',c),('near20',c[c.age.le(20)]),('near10',c[c.age.le(10)])]:
  for (study,i,j),w in z.groupby(['study','i','j']):
   for trait in axes:
    v=w.dropna(subset=[trait,'identity_excess','excess','logage','degree','imbalance']).copy()
    if len(v)<20 or v[trait].nunique()<2 or min(v[trait].eq(0).sum(),v[trait].gt(0).sum())<5 or len(set(v.sa)|set(v.sb))<8:continue
    predictors=[trait,'logage','degree','imbalance']
    cols=[x for x in predictors if v[x].std()>1e-8];X=np.c_[np.ones(len(v)),v[cols].to_numpy()]
    if np.linalg.matrix_rank(X)<X.shape[1]:continue
    outcomes=['identity','guild','identity_excess','excess','shared'];Y=v[outcomes].to_numpy()
    coef=np.linalg.lstsq(X,Y,rcond=None)[0][1]
    # same exact sample for each response. No inference from raw pair N.
    g0=v.iloc[0];p0=v[['sa','sb']].drop_duplicates()
    z0=dict(scope=scope,study=study,i=i,j=j,pair=g0.pair,block=g0.block,origin=g0.origin,consensus=bool(g0.consensus),between=bool(g0['between']),genus='source',axis=trait,n=len(v),species=len(set(v.sa)|set(v.sb)),fd=v.fd.mean(),poolrich=v.poolrich.mean(),area=g0.area,outer=g0.outer,frag250=g0.frag250,het=g0.het,dist=g0.dist)
    z0.update(dict(zip(['slope_'+k for k in outcomes],coef)))
    slopes.append(z0)
 s=pd.DataFrame(slopes);s.to_csv(O/'slopes225.csv.gz',index=False)
 for scope,v in s.groupby('scope'):
  for origin,z in [('all',v),('consensus',v[v.consensus])]:
   for scale,w in [('within',z[~z.between]),('between',z[z.between])]:
    for trait,q in w.groupby('axis'):
     k=f'{scope}/{origin}/{scale}/{trait}';ys=['slope_identity','slope_guild','slope_identity_excess','slope_excess','slope_shared']
     # Equal study weighting inside each island pair; then equal archipelago.
     u=q.groupby(['block','pair','i','j','origin','genus'],as_index=False)[ys].mean();des[k]=summary(u,ys);des[k]['networks']=len(q);des[k]['studies']=int(q.study.nunique());des[k]['pair_rows']=int(q.n.sum())
     ar=u.groupby(['block','pair'])[ys].mean().groupby('block').mean()
     dm[k]={y:{'n':len(ar),'sum':float(ar[y].sum()),'sum2':float(np.dot(ar[y],ar[y])),'positive':int((ar[y]>0).sum()),'target':des[k]['values'][y]} for y in ys}
     # Across island networks: does diversity modify the within-network slope?
     # Each study×island pair corresponds to one estimate, not the pair count.
     q=q.copy();q['genus']=q.study
     add(k+'/FD_slope',q,['slope_identity_excess','slope_excess'],['fd','poolrich','area','outer','frag250','het']+(['dist'] if scale=='between' else []))
     add(k+'/FD_slope_reduced',q,['slope_identity_excess','slope_excess'],['fd','poolrich','area']+(['dist'] if scale=='between' else []))
 receipts['community']={'rows':len(c),'within':int((~c.between).sum()),'between':int(c.between.sum()),'studies':int(c.study.nunique()),'islands':len(set(c.i)|set(c.j)),'archipelagos':int(c.block.nunique()),'oceanic_consensus':int(c.consensus.sum()),'congeners':int(c.congener.sum()),'near20':int(c.age.le(20).sum()),'near10':int(c.age.le(10).sum()),'network_axis_slopes':len(s)}
 R={'receipt':receipts,'traits':tr,'summaries':des,'moments':mom,'models':mods,'descriptive_moments':dm}
 (O/'result225.json.gz').write_bytes(gzip.compress(json.dumps(R,separators=(',',':'),allow_nan=False).encode(),mtime=0));print(receipts,'fits',len(mom),'descriptive',len(des),flush=True)
if __name__=='__main__':run()
