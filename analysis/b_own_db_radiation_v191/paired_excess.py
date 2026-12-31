"""Exact island pair x genus geographic-turnover reference.
Compare observed cross-island different-species guild distance to the cross-island
same-species distance using identical island pair and genus; this is not an
allopatric speciation estimate. Explicit observation imbalance controls.
"""
import argparse,pathlib,json,gzip
import numpy as np,pandas as pd
from scipy.stats import t
def model(d,y,terms,focus):
    d=d.dropna(subset=[y]+terms).copy()
    support=dict(rows=len(d),geographic_pairs=d.island_id.nunique(),genera=d.genus.nunique(),blocks=d.block.nunique())
    if len(d)<max(25,5*(len(terms)+1)) or min(support['geographic_pairs'],support['genera'],support['blocks'])<5:return dict(status='insufficient',support=support),None
    w=(1/d.groupby('island_id').island_id.transform('size')).to_numpy();w=w/w.sum()*len(w)
    X=d[terms].to_numpy(float)
    if len(terms):
        mu=np.average(X,axis=0,weights=w);sd=np.sqrt(np.average((X-mu)**2,axis=0,weights=w))
        keep=sd>1e-9;X=(X[:,keep]-mu[keep])/sd[keep];terms=[a for a,b in zip(terms,keep) if b]
    names=['mean']+terms
    X=np.c_[np.ones(len(d)),X]*np.sqrt(w)[:,None];Y=d[y].to_numpy()*np.sqrt(w)
    xx=X.T@X;xy=X.T@Y
    if np.linalg.matrix_rank(xx)<len(names) or np.linalg.cond(xx)>1e7:return dict(status='collinear',support=support),None
    b=np.linalg.solve(xx,xy);u=X*(Y-X@b)[:,None];iv=np.linalg.inv(xx);clusters={};meat={}
    for c in ['genus','block']:
        z=pd.Categorical(d[c]).codes;G=int(z.max()+1);clusters[c]=G
        U=np.column_stack([np.bincount(z,weights=u[:,j],minlength=G) for j in range(len(names))])
        H=U.T@U;meat[c]=H.tolist()
    r={}
    for f in names:
        if f not in focus:continue
        j=names.index(f);r[f]={'beta':float(b[j])}
        for c,H in meat.items():
            G=clusters[c];se=np.sqrt(max(0,(iv@np.array(H)@iv)[j,j]*G/(G-1)));q=t.ppf(.975,G-1)
            r[f][c]=[float(b[j]-q*se),float(b[j]+q*se)]
    return dict(status='fit',support=support,coefficients=r),dict(terms=names,xx=xx.tolist(),xy=xy.tolist(),clusters=clusters,meat=meat)
def main(p,o):
    r,m={},{};receipt={}
    for minv in (2,3):
        w=pd.read_csv(p/f'private_pairs_{minv}.csv.gz',dtype={'island_id':str})
        w=w[w.kind.str.startswith('between')].copy();w['different']=w.kind.ne('between_island_same_species').astype(int)
        for level,ww in [('all',w),('shared_study_only',w[w.shared_study.eq(1)])]:
            keys=['island_id','genus','block','different']
            fields=['hellinger','jaccard','pool_simp','pool_log_visitors','pool_coverage','log_degree','log_studies','classified','shared_study','log_distance','area','outer_gap','nearest_island','fragment','climate_heterogeneity']
            z=ww.groupby(keys).agg(**{k:(k,'mean') for k in fields},pair_n=('species_pair','size')).reset_index()
            a=z[z.different.eq(1)].drop(columns='different');b=z[z.different.eq(0)].drop(columns='different')
            d=a.merge(b,on=keys[:-1],suffixes=('_different','_same'),validate='one_to_one')
            for c in ['hellinger','jaccard','log_degree','log_studies','classified','shared_study']:d[c+'_excess']=d[c+'_different']-d[c+'_same']
            for c in ['pool_simp','pool_log_visitors','pool_coverage','log_distance','area','outer_gap','nearest_island','fragment','climate_heterogeneity']:
                assert np.allclose(d[c+'_different'],d[c+'_same'],equal_nan=True)
                d[c]=d[c+'_same']
            k=f'{minv}/{level}';receipt[k]=dict(rows=len(d),geographic_pairs=d.island_id.nunique(),genera=d.genus.nunique(),blocks=d.block.nunique(),
                different_pairs=int(d.pair_n_different.sum()),same_pairs=int(d.pair_n_same.sum()),
                raw_mean_guild_excess=float(d.hellinger_excess.mean()) if len(d) else None,raw_mean_identity_excess=float(d.jaccard_excess.mean()) if len(d) else None,raw_mean_shared_study_excess=float(d.shared_study_excess.mean()) if len(d) else None)
            for y in ['hellinger_excess','jaccard_excess']:
                for spec,terms in [('mean',[]),('simplicity',['pool_simp']),('effort_adjusted',['pool_simp','log_degree_excess','shared_study_excess']),('geography',['pool_simp','area','outer_gap','nearest_island','fragment','climate_heterogeneity','log_degree_excess','shared_study_excess']),('full',['pool_simp','log_degree_excess','shared_study_excess','pool_log_visitors','log_distance','log_studies_excess'])]:
                    key=k+'/'+y+'/'+spec
                    a,b=model(d,y,terms,['mean','pool_simp']);r[key]=a
                    if b is not None:m[key]=b
            print(k,receipt[k],flush=True)
    report=dict(support=receipt,attempted=len(r),fitted=len(m),models=r)
    (o/'paired_excess.json').write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item()))
    (o/'paired_moments.gz').write_bytes(gzip.compress(json.dumps(m,allow_nan=False,separators=(',',':'),default=lambda x:x.item()).encode(),mtime=0))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);v=p.parse_args();main(v.input,v.out)
