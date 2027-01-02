"""Within-study audit against source pooling and conditioning on shared identity.
The focal full genus is excluded from the nonfocal availability pool. The
overlap-conditioned null draws shared and exclusive identities jointly without
replacement from the same pool, fixing both degrees and observed overlap.
"""
from model224 import *
from scipy.stats import t
def run():
 g,_=geo_data();ge=g.set_index('island_id')
 n=pd.read_csv(P/'v216_owner/native216.csv.gz');n=n.merge(g[['island_id','reg']],on='island_id',validate='many_to_one')
 z=pd.read_csv(P/'v216_owner/named216.csv.gz');z=z[z.island_id.isin(ge.index)&z.guild.isin(G)].copy()
 # Base source-local provenance is retained; only old source studies form
 # this independent sensitivity. GloBI 224 records enter aggregate analysis.
 z=z.merge(n[['island_id','species','status_known','strict']],on=['island_id','species'],validate='many_to_one')
 bad=z[['visitor_key','guild']].drop_duplicates();z=z[~z.visitor_key.isin(set(bad[bad.visitor_key.duplicated(False)].visitor_key))]
 z=z[['island_id','study','species','genus','visitor_key','guild','status_known','strict']].drop_duplicates()
 tree=Tree(P/'v221_trees/GBOTB.tre')
 rr=[]
 for (i,study),w in z.groupby(['island_id','study']):
  if w.species.nunique()<7 or w.visitor_key.nunique()<8:continue
  g0=ge.loc[i]
  for gen,v in w.groupby('genus'):
   x=w[w.genus.ne(gen)]
   if x.genus.nunique()<3 or x.species.nunique()<5 or len(x)<10:continue
   p=x[['visitor_key','guild']].drop_duplicates().sort_values('visitor_key')
   c=p.guild.value_counts().reindex(G,fill_value=0).to_numpy();N=len(p)
   if N<8:continue
   fd=1-np.sum(c*(c-1))/(N*(N-1));codes=pd.Categorical(p.guild,categories=G).codes
   V={j:set(k.visitor_key) for j,k in v.groupby('species') if j in tree.tips and k.status_known.iloc[0]}
   v0=v.drop_duplicates('species').set_index('species')
   for s,j in itertools.combinations(sorted(V),2):
    a,b=V[s],V[j];da,db=len(a),len(b);u=len(a&b)
    if min(da,db)<2 or da+db-u>N:continue
    cs=v[v.species.eq(s)].guild.value_counts().reindex(G,fill_value=0).to_numpy()/da
    ct=v[v.species.eq(j)].guild.value_counts().reindex(G,fill_value=0).to_numpy()/db
    obs=hell(cs,ct)
    ex=1-np.dot(esqrt(c,da),esqrt(c,db))
    seed=int.from_bytes(hashlib.sha256(f'224study|{i}|{study}|{s}|{j}'.encode()).digest()[:8],'little')
    rng=np.random.default_rng(seed);nc=da+db-u
    ix=np.argpartition(rng.random((1024,N)),nc-1,axis=1)[:,:nc]
    # Sort sampled indices by random order to ensure uniform assignment to slots.
    # argpartition prefix is unordered but not guaranteed random ordering.
    rank=rng.random(ix.shape).argsort(axis=1);ix=np.take_along_axis(ix,rank,axis=1)
    ia=ix[:,:da];ib=np.concatenate([ix[:,:u],ix[:,da:]],axis=1)
    aa=np.stack([(codes[ia]==k).mean(axis=1) for k in range(len(G))],axis=1)
    bb=np.stack([(codes[ib]==k).mean(axis=1) for k in range(len(G))],axis=1)
    en=float(np.mean(1-np.sqrt(aa*bb).sum(axis=1)))
    rr.append(dict(block=g0.archipelago,origin=g0.ori,genus=gen,pair=i,i=i,j=i,study=study,sa=s,sb=j,strict=float(v0.loc[s].strict and v0.loc[j].strict),fd=fd,poolrich=np.log1p(N),degree=np.log1p(min(da,db)),guild=obs,null_guild=ex,excess=obs-ex,conditional_null=en,conditional_excess=obs-en,shared=u,frag250=g0.frag250,area=g0.area,outer=g0.outer,het=g0.het))
 d=pd.DataFrame(rr)
 if d.empty:
  print('no study comparisons');return
 age,sis=tree.pairage(d.sa,d.sb);d['age']=age;d=d[d.age.gt(.001)].copy();d['logage']=np.log(d.age)
 d.to_csv(O/'study224.csv.gz',index=False)
 receipt={'raw_pairs':len(d),'studies':int(d.study.nunique()),'study_islands':int(d[['i','study']].drop_duplicates().shape[0])};summ={};models={};mom={}
 ys=['guild','null_guild','excess','conditional_null','conditional_excess']
 for lab,w in [('all',d),('oceanic',d[d.origin.eq('oceanic')])]:
  if w.empty:continue
  q=w.groupby(['block','origin','genus','pair','i','j'],as_index=False)[ys].mean()
  summ[lab]={'n':len(w),'studies':int(w.study.nunique()),'summary':summary(q,ys)}
  # Exact sign test is descriptive: directions by independent archipelago.
  vals=q.groupby(['block','pair'])[ys].mean().groupby('block').mean()
  summ[lab]['negative_archipelagos']={a:int((vals[a]<0).sum()) for a in ['excess','conditional_excess']}
  for spec,xs in [('light',['fd','poolrich','degree','logage','area']),('full',['fd','poolrich','degree','logage','area','outer','frag250','het'])]:
   yy=['guild','null_guild','excess','conditional_excess']
   u=w.dropna(subset=yy+xs).groupby(['block','origin','genus','pair','i','j'],as_index=False)[yy+xs].mean()
   r,mm=fit(u,yy,xs,[],'pair');models[lab+'/'+spec]=r
   if mm:mom[lab+'/'+spec]=mm
 val={'receipt':receipt,'summaries':summ,'models':models,'moments':mom}
 (O/'study_result224.json.gz').write_bytes(gzip.compress(json.dumps(val,allow_nan=False,separators=(',',':')).encode(),mtime=0));print(json.dumps({'receipt':receipt,'summaries':summ},indent=2))
if __name__=='__main__':run()
