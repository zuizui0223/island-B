"""Aggregate-only v65. Python 3.12, numpy/pandas/scipy."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
REGIONS=['tropical','pooled','northern_high_latitude','northern_midlatitude','southern_extratropical']
def interval(b,s,G):
    m=t.ppf(.975,G-1)*s
    return b-m,b+m
def design(geo):
    v=['li','la','ln']+PCS
    x=geo[v]; x=(x-x.mean())/x.std(ddof=0)
    x=x.loc[:,x.notna().all()]
    assert 'li' in x.columns and x.columns[0]=='li'
    if geo.analysis_regime.nunique()>1:
        x=x.join(pd.get_dummies(geo.analysis_regime,drop_first=True,dtype=float))
    return np.column_stack([np.ones(len(x)),x.to_numpy(float)])
def blockscores(a,groups):
    g=pd.factorize(groups)[0]; assert (g>=0).all()
    G=g.max()+1
    out=np.zeros((G,)+a.shape[1:])
    np.add.at(out,g,a)
    return out
def families(o,geo):
    counts=pd.crosstab(o.island_id,o.wfam).reindex(geo.index,fill_value=0)
    allrows=[]; summaries=[]
    for reg in REGIONS:
        g=geo if reg=='pooled' else geo[geo.analysis_regime.eq(reg)]
        if len(g)<50 or g.spatial_block.nunique()<10: continue
        c=counts.loc[g.index]; y=100*c.div(g.N,axis=0)
        X=design(g); p=np.linalg.pinv(X); b=p@y.to_numpy(); e=y.to_numpy()-X@b
        scores=blockscores(p[1,:,None]*e,g.spatial_block)
        G=len(scores); N=len(g); k=np.linalg.matrix_rank(X)
        scores*=np.sqrt(G/(G-1)*(N-1)/(N-k))
        se=np.sqrt((scores**2).sum(axis=0)); lo,hi=interval(b[1],se,G)
        occupied=(c>0).sum(); occupied_blocks=(c>0).groupby(g.spatial_block).max().sum()
        mean=y.mean(); elig=(occupied>=20)&(occupied_blocks>=10)
        r=pd.DataFrame(dict(region=reg,family=c.columns,islands=N,blocks=G,occupied=occupied.to_numpy(),occupied_blocks=occupied_blocks.to_numpy(),mean_pct=mean.to_numpy(),slope_pp=b[1],lower=lo,upper=hi,eligible=elig.to_numpy()))
        r['relative_slope']=r.slope_pp/r.mean_pct.replace(0,np.nan)
        f=r[r.family.eq('Fabaceae')].iloc[0]
        peer=r.eligible&r.mean_pct.between(.5*f.mean_pct,2*f.mean_pct)&~r.family.eq('Fabaceae')
        comp=peer|r.family.eq('Fabaceae')
        r['comparable_to_fabaceae']=comp
        r['rank_pp']=r.slope_pp.where(r.eligible).rank(method='min')
        r['rank_relative']=r.relative_slope.where(r.eligible).rank(method='min')
        r['rank_comparable_pp']=r.slope_pp.where(comp).rank(method='min')
        r['rank_comparable_relative']=r.relative_slope.where(comp).rank(method='min')
        f=r[r.family.eq('Fabaceae')].iloc[0]; fi=np.flatnonzero(r.family.eq('Fabaceae'))[0]
        n=int(peer.sum())
        if n:
            d=float(f.slope_pp-r.loc[peer,'slope_pp'].mean())
            sd=np.sqrt(np.sum((scores[:,fi]-scores[:,peer.to_numpy()].mean(axis=1))**2)); dl,dh=interval(d,sd,G)
        else: d=dl=dh=np.nan
        gate=bool(n>=10 and f.eligible and f.upper<0 and f.rank_comparable_pp/(n+1)<=.1 and f.rank_comparable_relative/(n+1)<=.1 and dh<0)
        summaries.append(dict(region=reg,islands=N,blocks=G,eligible_families=int(elig.sum()),comparable_peers=n,fab_mean_pct=f.mean_pct,fab_slope_pp=f.slope_pp,fab_lower=f.lower,fab_upper=f.upper,fab_relative=f.relative_slope,fab_rank_pp=f.rank_pp,fab_rank_relative=f.rank_relative,peer_rank_pp=f.rank_comparable_pp,peer_rank_relative=f.rank_comparable_relative,contrast_pp=d,contrast_lower=dl,contrast_upper=dh,gate_pass=gate))
        allrows.append(r)
    return pd.concat(allrows,ignore_index=True),pd.DataFrame(summaries)
def unanimous(s,key,val):
    z=s[[key,val]].dropna().drop_duplicates()
    z=z[~z[key].duplicated(keep=False)]
    return z.set_index(key)[val]
def trait_by_acc(o,lookup):
    # All available exact accepted and original spellings; reject conflicting values.
    a=o[['acc','accepted_species']].drop_duplicates()
    x=pd.concat([a[['acc']].assign(v=a.acc.map(lookup)),a[['acc']].assign(v=a.accepted_species.map(lookup))])
    return unanimous(x,'acc','v')
def wfit(data,X,mode=False,lineage=False):
    w=1/data.groupby('island_id').island_id.transform('size').to_numpy(float)
    y=100*data.y.to_numpy(float)
    X=X.copy()
    if mode:
        X=np.column_stack([X,pd.get_dummies(data['mode'],drop_first=True,dtype=float).to_numpy()])
    # Weighted Frisch-Waugh-Lovell within genus; removes lineage mean
    if lineage:
        z=np.column_stack([y,X]); wg=pd.Series(w).groupby(data.g.to_numpy()).transform('sum').to_numpy()
        m=pd.DataFrame(z*w[:,None]).groupby(data.g.to_numpy()).transform('sum').to_numpy()/wg[:,None]
        z-=m; y=z[:,0]; X=z[:,1:]
    sw=np.sqrt(w)
    P=np.linalg.pinv(X*sw[:,None],rcond=1e-12); beta=P@(y*sw)
    e=y-X@beta
    # Ensure distance slope identified after partialling other columns
    xr=X[:,1]*sw
    other=np.delete(X,1,axis=1)*sw[:,None]
    if np.linalg.norm(xr-other@np.linalg.lstsq(other,xr,rcond=1e-12)[0])<1e-7: raise ValueError('distance coefficient unidentified')
    v=P[1]*sw*e
    rank=np.linalg.matrix_rank(X*sw[:,None])+(data.g.nunique() if lineage else 0)
    def score(group):
        s=blockscores(v,group); G=len(s); n=len(data)
        return s*np.sqrt(G/(G-1)*(n-1)/(n-rank))
    sb=score(data.spatial_block); sg=score(data.g)
    b=float(beta[1]); lo,hi=interval(b,np.linalg.norm(sb),len(sb))
    return b,lo,hi,sb,sg
def flowers(o,geo,sym,traits,disp):
    o=o[o.wfam.eq('Fabaceae')&o.island_id.isin(geo.index[geo.analysis_regime.eq('tropical')])].copy()
    w=pd.read_csv(sym,low_memory=False)
    w=w[w.raw_symmetry.isin(['BiSymmetry','RadSymmetry'])]
    o['bilateral']=o.acc.map(trait_by_acc(o,unanimous(w,'accepted_species','raw_symmetry'))).map({'BiSymmetry':1.,'RadSymmetry':0.})
    c=pd.read_csv(traits,low_memory=False); c=c[c.trait_name.eq('flower_primary_color')&c.multistate.astype(str).str.lower().eq('false')]
    x=o.acc.map(trait_by_acc(o,unanimous(c,'accepted_species','normalized_value')))
    o['yellow']=x.eq('yellow_orange').where(x.notna()).astype(float)
    j=pd.read_csv(disp,low_memory=False); o['mode']=o.acc.map(unanimous(j,'Accepted_Name','Seed_Dispersal_Category'))
    o['g']=o.acc.str.split().str[0]; o=o.drop_duplicates(['island_id','acc'])
    rows=[]; support=[]
    for y in ['bilateral','yellow']:
        s=o.dropna(subset=[y,'mode']).copy(); nn=s.groupby('island_id').size(); s=s[s.island_id.isin(nn[nn>=5].index)].copy()
        g=geo.loc[geo.index.intersection(s.island_id.unique())].copy()
        s=s.merge(g[['spatial_block']],left_on='island_id',right_index=True)
        n,G,J,M=len(g),g.spatial_block.nunique(),s.g.nunique(),s['mode'].nunique()
        var=s.groupby('g').agg(y=(y,'nunique'),m=('mode','nunique'))
        gate=n>=100 and G>=20 and J>=20 and M>=2
        support.append(dict(outcome=y,all_legume_records=len(o),all_trait_records=int(o[y].notna().sum()),all_joint_records=int(o[[y,'mode']].notna().all(axis=1).sum()),islands=n,blocks=G,genera=J,modes=M,joint_records=len(s),joint_species=s.acc.nunique(),variable_trait_genera=int((var.y>1).sum()),variable_mode_genera=int((var.m>1).sum()),support_pass=gate))
        if not gate: continue
        ix=pd.DataFrame(design(g),index=g.index)
        s=s.reset_index(drop=True); s['y']=s[y]; X=ix.loc[s.island_id].to_numpy()
        base=wfit(s,X)
        full=o[o.island_id.isin(g.index)&o[y].notna()].copy().merge(g[['spatial_block']],left_on='island_id',right_index=True).reset_index(drop=True); full['y']=full[y]
        f=wfit(full,ix.loc[full.island_id].to_numpy())
        rows.append(dict(outcome=y,model='all_trait_same_islands',islands=n,records=len(full),slope_pp=f[0],lower=f[1],upper=f[2]))
        for lab,md,ln in [('paired_baseline',False,False),('dispersal',True,False),('genus',False,True),('joint',True,True)]:
            b,lo,hi,sb,sg=wfit(s,X,md,ln)
            delta=b-base[0]; dl,dh=interval(delta,np.linalg.norm(sb-base[3]),G); gl,gh=interval(delta,np.linalg.norm(sg-base[4]),J)
            reduction=1-abs(b)/abs(base[0]) if abs(base[0])>1e-10 else np.nan
            evidence=bool(lab=='joint' and (base[1]>0 or base[2]<0) and b*base[0]>=0 and reduction>=.25 and ((base[0]>0 and dh<0) or (base[0]<0 and dl>0)))
            rows.append(dict(outcome=y,model=lab,islands=n,records=len(s),slope_pp=b,lower=lo,upper=hi,delta_pp=delta,delta_lower=dl,delta_upper=dh,delta_genus_lower=gl,delta_genus_upper=gh,reduction_fraction=reduction,attenuation_gate=evidence))
    return pd.DataFrame(support),pd.DataFrame(rows)
def main():
    a=argparse.ArgumentParser()
    for x in ['native','geography','islands','symmetry','traits','dispersal','output']:a.add_argument('--'+x,type=Path,required=True)
    A=a.parse_args();A.output.mkdir(parents=True,exist_ok=True)
    o=pd.read_pickle(A.native);o=o[o.origin_status.eq('native')].dropna(subset=['acc','wfam']).copy()
    # retain aliases for trait reconciliation; counts are unique accepted species
    aliases=o.copy();o=o.drop_duplicates(['island_id','acc'])
    N=o.groupby('island_id').acc.nunique()
    m=pd.read_csv(A.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    c=pd.read_csv(A.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
    geo=m.join(c,how='inner').dropna().join(N.rename('N'))
    geo=geo[geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)&geo.N.ge(50)]
    geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln']=np.log10(geo.N)
    o=o[o.island_id.isin(geo.index)]
    fam,summary=families(o,geo)
    support,models=flowers(aliases[aliases.island_id.isin(geo.index)],geo,A.symmetry,A.traits,A.dispersal)
    for name,d in [('FAMILIES',fam),('FABACEAE',summary),('FLOWER_SUPPORT',support),('FLOWER_MODELS',models)]:
        d.to_csv(A.output/(name+'.csv'),index=False,float_format='%.9g'); print(name, d.to_string(index=False) if name!='FAMILIES' else f'{len(d)} rows')
if __name__=='__main__':main()
