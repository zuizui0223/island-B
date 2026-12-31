"""Exact conditional island overlap on the fixed v177 pair/region roster.

Uniform null: hypergeometric. Weighted null: independent fixed-cardinality
subsets with probability proportional to product of nonfocal native richness+1.
No extrapolation of species occurrence beyond documented ledger islands.
"""
import argparse,hashlib,json,pathlib,sys,zipfile
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
from scipy.stats import hypergeom
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v176'))
from carrier import readmaster

def inclusion(w,k):
    """Exact first-order inclusion probabilities under product-weight subsets."""
    w=np.asarray(w,float);m=len(w)
    if k==0:return np.zeros(m)
    if k==m:return np.ones(m)
    assert 0<k<m and (w>0).all()
    w=w/w.max()
    f=np.zeros((m+1,k+1));b=np.zeros_like(f);f[0,0]=b[m,0]=1.
    for i in range(m):
        f[i+1]=f[i];f[i+1,1:]+=w[i]*f[i,:-1]
    for i in range(m-1,-1,-1):
        b[i]=b[i+1];b[i,1:]+=w[i]*b[i+1,:-1]
    p=np.array([w[i]*np.dot(f[i,:k],b[i+1,k-1::-1])/f[m,k] for i in range(m)])
    assert np.isclose(p.sum(),k,rtol=1e-9) and (p<=1+1e-9).all()
    return np.clip(p,0,1)

def selftest():
    import itertools
    rng=np.random.default_rng(84)
    for m in [3,5,8]:
        w=rng.uniform(.1,4,m)
        for k in range(1,m+1):
            p=inclusion(w,k);allsets=list(itertools.combinations(range(m),k))
            a=np.array([np.prod(w[list(x)]) for x in allsets]);a/=a.sum()
            q=np.array([sum(r for r,s in zip(a,allsets) if i in s) for i in range(m)])
            assert np.allclose(p,q)
            assert np.allclose(inclusion(np.ones(m),k),k/m)
    print('exact subset expectation tests passed')

def main(p):
    selftest()
    q=pd.read_csv(p/'v177_pairs.csv.gz');assert len(q)==5424
    n,_=readmaster(p)
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy())
    xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete');out=[];counts={}
    survey=set(n.island_id)
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
        rm=geo.set_index('island_id').region.map(lambda i:f'{dist}:{i}')
        nn=n.assign(region=n.island_id.map(rm))
        d=q[q.protocol.eq('range'+str(dist))]
        for ri,dd in d.groupby('region'):
            nr=nn[nn.region.eq(ri)];islands=sorted(nr.island_id.unique());m=len(islands)
            assert m==dd.n_islands.iloc[0] and dd.n_islands.eq(m).all()
            members=nr.groupby('species').island_id.agg(set).to_dict()
            richness=nr.groupby('island_id').species.nunique().reindex(islands).to_numpy()
            for g,dg in dd.groupby('genus'):
                focal=nr[nr.genus.eq(g)].groupby('island_id').species.nunique().reindex(islands,fill_value=0).to_numpy()
                w=richness-focal+1;assert min(w)>0
                cache={}
                for idx,r in dg.iterrows():
                    a,b=r.pair_key.split('|');A,B=members[a],members[b]
                    k,l=sorted((len(A),len(B)));h=len(A&B)
                    lo=max(0,k+l-m);hi=min(k,l);width=hi-lo
                    assert lo<=h<=hi and int(h==0)==r.disjoint
                    raw=1-h/(k+l-h);assert np.isclose(raw,r.geo_jaccard)
                    un=k*l/m
                    for k0 in [k,l]:
                        if k0 not in cache:cache[k0]=inclusion(w,k0)
                    we=float(cache[k]@cache[l]);assert lo-1e-7<=we<=hi+1e-7
                    hs=np.arange(lo,hi+1);pr=hypergeom.pmf(hs,m,k,l)
                    j0=float(pr@(1-hs/(k+l-hs)))
                    out.append(dict(index=int(idx),min_range=k,max_range=l,overlap=h,feasible_width=width,
                      min_occupancy=k/m,max_occupancy=l/m,expected_jaccard=j0,
                      excess_jaccard=raw-j0 if width else np.nan,
                      expected_overlap_uniform=un,expected_overlap_weighted=we,
                      excess_uniform=(un-h)/width if width else np.nan,
                      excess_weighted=(we-h)/width if width else np.nan,
                      expected_disjoint_uniform=float(hypergeom.pmf(0,m,k,l))))
        print('made',dist,len(out),flush=True)
    o=pd.DataFrame(out).set_index('index').reindex(q.index)
    assert len(o)==len(q) and o.feasible_width.notna().all()
    d=pd.concat([q,o],axis=1);assert not d.columns.duplicated().any()
    for prot,g in d.groupby('protocol'):
        z=g[g.feasible_width.gt(0)]
        counts[prot]={'rows':len(g),'regions':g.region.nunique(),'pairs':g.pair_key.nunique(),
          'disjoint':int(g.disjoint.sum()),'informative':len(z),'informative_pairs':z.pair_key.nunique(),
          'informative_regions':z.region.nunique(),'informative_disjoint':int(z.disjoint.sum()),
          'forced_overlap':int(g.feasible_width.eq(0).sum()),
          'expected_disjoint':float(g.expected_disjoint_uniform.sum()),
          'mean_actual_overlap_deficit_uniform':float(z.excess_uniform.mean()),
          'mean_actual_overlap_deficit_weighted':float(z.excess_weighted.mean())}
    rec={'population':'fixed v177 pair-region roster','native_species':n.species.nunique(),'native_islands':n.island_id.nunique(),
       'sha256':{f:hashlib.sha256((p/f).read_bytes()).hexdigest() for f in ['v177_pairs.csv.gz','chapter1_status_flora.csv.gz','corrected_geo.csv','master.zip']},
       'panels':counts}
    d.to_csv(p/'v179_occupancy_pairs.csv.gz',index=False)
    (p/'v179_occupancy_receipt.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
    print(json.dumps(counts,indent=2),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--private',type=pathlib.Path,required=True);main(a.parse_args().private)
