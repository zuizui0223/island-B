"""Exact equal-count functional-guild distance on focal endemic pairs.
Random draws are analytical hypergeometric draws without replacement, not new
observations. Nonfocal-pool null is an availability reference, not a mechanism.
All comparison rows derive from the frozen exact-polygon v193 carrier.
"""
import argparse,functools,itertools,json,math,pathlib,sys
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
for v in [188,189,190,191]:sys.path.insert(0,str(ROOT/f'b_own_db_radiation_v{v}'))
from pool import native,load_network

def distribution(counts,m):
    c=np.asarray(counts,dtype=int);n=int(c.sum())
    if n<m:return None
    # m=2 or 3; enumerate multiset category samples, weighted by combinations.
    idx=np.flatnonzero(c);out=[]
    for ix in itertools.combinations_with_replacement(idx,m):
        q=np.bincount(ix,minlength=len(c));ok=(q<=c).all()
        if not ok:continue
        w=math.prod(math.comb(int(a),int(b)) for a,b in zip(c,q))/math.comb(n,m)
        out.append((np.sqrt(q/m),w))
    X=np.stack([a for a,b in out]);p=np.array([b for a,b in out]);assert np.isclose(p.sum(),1)
    return X,p

def expected(a,b,m):
    da=distribution(a,m);db=distribution(b,m)
    if da is None or db is None:return np.nan
    x,p=da;y,q=db
    mat=np.sqrt(np.clip(1-x@y.T,0,1));return float(p@mat@q)

def main(p,extra,pairs,o,baseline):
    n=native(p);l,oldreg,_=load_network(p,n,True)
    for f in [p/'v191_owner/alias_new.csv.gz',p/'v192_owner/locality_new.csv.gz',extra]:
        q=pd.read_csv(f,keep_default_na=False,dtype={'island_id':str});l=pd.concat([l,q[l.columns]],ignore_index=True)
    known=pd.concat([l[['visitor_key','guild']],pd.DataFrame(list(oldreg.items()),columns=['visitor_key','guild'])]).drop_duplicates()
    known=known[~known.guild.isin(['unresolved',''])];known=known[~known.visitor_key.duplicated(keep=False)]
    reg=known.set_index('visitor_key').guild.to_dict()
    l['guild']=l.visitor_key.map(reg);l=l.dropna(subset=['guild'])
    cats=sorted(l.guild.unique());pools={i:q[['genus','visitor_key','guild']].drop_duplicates() for i,q in l.groupby('island_id')}
    def vector(v):return tuple(v[['visitor_key','guild']].drop_duplicates().guild.value_counts().reindex(cats,fill_value=0).tolist())
    @functools.lru_cache(maxsize=None)
    def focal(i,s):return vector(l[l.island_id.eq(i)&l.species.eq(s)])
    @functools.lru_cache(maxsize=None)
    def pool(i,g):
        q=pools[i];return vector(q[q.genus.ne(g)])
    s=n.groupby('species').island_id.agg(set).to_dict()
    d=pd.read_csv(pairs,low_memory=False);d=d[d.min_degree.ge(2)].copy()
    assert len(d)>0
    for i,r in d.iterrows():
        sp=r.species_pair.split('|'); assert len(sp)==2 and len(s[sp[0]])==len(s[sp[1]])==1
        a=next(iter(s[sp[0]]));b=next(iter(s[sp[1]]))
        x=focal(a,sp[0]);y=focal(b,sp[1]);u=pool(a,r.genus);v=pool(b,r.genus)
        assert min(sum(x),sum(y))==r.min_degree
        for m in [2,3]:
            if r.min_degree<m:continue
            z=expected(x,y,m);null=expected(u,v,m)
            d.loc[i,f'focal_{m}']=z;d.loc[i,f'pool_{m}']=null;d.loc[i,f'excess_{m}']=z-null
    prev=pd.read_csv(baseline,low_memory=False)
    fixed=prev[prev.hellinger.notna()][['island_id','genus','species_pair','fd','pool_guild_turnover','hellinger']].merge(pd.read_csv(pairs,low_memory=False).dropna(subset=['hellinger'])[['island_id','genus','block','species_pair','fd','pool_guild_turnover','hellinger']],on=['island_id','genus','species_pair'],suffixes=('_old','_new'),validate='one_to_one')
    def summary(z,cols):
        if not len(z):return {'units':0,'sum':[],'cross':[],'genera':0,'blocks':0,'island_pairs':0}
        t=z.groupby(['island_id','genus','block'])[cols].mean().reset_index()
        X=t[cols].to_numpy(float);return {'units':len(t),'genera':t.genus.nunique(),'blocks':t.block.nunique(),'island_pairs':t.island_id.nunique(),'columns':cols,'sum':X.sum(0).tolist(),'cross':(X.T@X).tolist()}
    out={}
    for m in [2,3]:
        z=d.dropna(subset=[f'excess_{m}']);cols=['fd','pool_guild_turnover','hellinger',f'focal_{m}',f'pool_{m}',f'excess_{m}']
        out[str(m)]={'pairs':len(z),'summary':summary(z,cols)}
    out['fixed_v192_1']={'pairs':len(fixed),'summary':summary(fixed,['fd_old','hellinger_old','fd_new','hellinger_new','pool_guild_turnover_old','pool_guild_turnover_new'])}
    o.mkdir(parents=True,exist_ok=True);d.to_csv(o/'private_rarefied.csv.gz',index=False)
    (o/'rarefied.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item()))
    print('rarefied',[(k,v['pairs'],v['summary']['units']) for k,v in out.items()],flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);a.add_argument('--extra',type=pathlib.Path,required=True);a.add_argument('--pairs',type=pathlib.Path,required=True);a.add_argument('--baseline',type=pathlib.Path,required=True);a.add_argument('--out',type=pathlib.Path,required=True);v=a.parse_args();main(v.private,v.extra,v.pairs,v.out,v.baseline)
