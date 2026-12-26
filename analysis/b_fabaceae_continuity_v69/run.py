#!/usr/bin/env python3
"""B v69: source-corrected trait bridge and regional measured-pool continuity test."""
import argparse,base64,hashlib,io,json,sys,zipfile
from collections import defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
PCS=['climate_pc1','climate_pc2','climate_pc3','climate_pc4']
DRAWS=199
def name(s):
    if not isinstance(s,str):return None
    p=s.replace('_',' ').strip().split()
    return ' '.join(p).casefold() if len(p)==2 and all(x.replace('-','').isalpha() for x in p) else None
def aliasmap(o):
    d=defaultdict(set)
    for r in o[['acc','accepted_species']].drop_duplicates().itertuples(index=False):
        for k in (name(r.acc),name(r.accepted_species)):
            if k is not None:d[k].add(r.acc)
    return {k:next(iter(v)) for k,v in d.items() if len(v)==1},sum(len(v)>1 for v in d.values())
def load_keasar(fd,aliases):
    raw=base64.b64decode((fd/'data/keasar_2026_v1_appendix_s2_s3.zip.b64').read_text())
    with zipfile.ZipFile(io.BytesIO(raw)) as z:b=z.read('Appendix S2.csv')
    assert hashlib.sha256(b).hexdigest()=='c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e'
    p=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',encoding_errors='replace')
    p['acc']=p.Species.map(name).map(aliases)
    p['tube']=pd.to_numeric(p.Tube_length,errors='coerce')
    m=p[p.Source.fillna('').str.strip().ne('')&p.tube.between(0,200)&p.acc.notna()].groupby('acc').tube.median()
    shape=p[p.Floral_shape_class.isin(['Flag','Gullet','Tube','Funnel','Dish','Bell'])&p.acc.notna()][['acc','Floral_shape_class']].drop_duplicates()
    shape=shape[~shape.acc.duplicated(keep=False)].set_index('acc').Floral_shape_class
    return np.log1p(m),shape
def load_mech(fd,aliases):
    d=pd.concat([pd.read_csv(fd/'data'/f) for f in ['fabaceae_pollen_mechanisms_20261224.csv','fabaceae_pollen_mechanisms_extension_20261224.csv']],ignore_index=True)
    d['acc']=d.species.map(name).map(aliases)
    d=d.dropna(subset=['acc'])[['acc','mechanism']].drop_duplicates()
    return d[~d.acc.duplicated(keep=False)].set_index('acc').mechanism
def visitors(fd,aliases):
    sys.path.insert(0,str(fd/'scripts'))
    from external_eupolltrait_plant_identity import (load_traits,corrected_traits,scope,components,prepare_network,focal_visits,BASE,SOURCES,PLANT,download)
    tax,m,_,pins=load_traits();tr,_=corrected_traits(m,'bee')
    with TemporaryDirectory() as td:
        p=Path(td);npins={f:download(BASE+f,p/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(p/'Interaction_data.csv.gz',dtype=str,encoding_errors='replace',low_memory=False);md=pd.read_csv(p/'Metadata.csv',dtype=str)
    keys,_=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    v,vi=focal_visits(val,tr,tax);assert len(raw)==623476 and vi['trait_linked_rows']==438950
    v['acc']=v[PLANT].map(name).map(aliases)
    cut=float(np.quantile([tr[n] for n in v.name.unique()],.75))
    rows=[]
    for key,g in v.groupby(['Study_id','year','Latitude','Longitude']):
        if g[PLANT].nunique()<5 or g.name.nunique()<5:continue
        for sp,h in g.dropna(subset=['acc']).groupby('acc'):
            x=np.array([tr[n] for n in sorted(h.name.unique())])
            rows.append((sp,mp[key[0]],float(x.mean()),float((x>=cut).mean())))
    z=pd.DataFrame(rows,columns=['acc','group','mean_size','large_fraction'])
    q=z.groupby(['acc','group'])[['mean_size','large_fraction']].mean()
    agg=q.groupby('acc').mean(); agg['groups']=q.groupby('acc').size()
    return agg,{'trait_pins':pins,'network_pins':npins,'large_threshold_log2_itd':cut,'web_records':len(z)}
def metric(x):
    """Rowwise mean, Rao and normalized max gap, including duplicate trait values."""
    z=np.sort(np.atleast_2d(np.asarray(x,float)),axis=1);n=z.shape[1]
    sp=z[:,-1]-z[:,0]
    gap=np.max(np.diff(z,axis=1),axis=1)
    norm=np.divide(gap,sp,out=np.full_like(sp,np.nan),where=sp>1e-12)
    rao=2*z@((2*np.arange(n)-n+1)/n**2)
    return np.column_stack([z.mean(axis=1),rao,norm,sp])
def simulate(pools,counts,genus,rng):
    chunks=[]
    for k,n in counts:
        pool=pools[k]
        assert len(pool)>=n
        if len(pool)==n: z=np.broadcast_to(pool,(DRAWS,n))
        else:
            ix=np.argpartition(rng.random((DRAWS,len(pool))),n-1,axis=1)[:,:n];z=pool[ix]
        chunks.append(z)
    return metric(np.concatenate(chunks,axis=1))
def regression(d,y,minimum,genus_count,kind):
    import statsmodels.api as sm
    fields=['li','la','ln_all','ln_legume','coverage']+PCS
    d=d.dropna(subset=[y]+fields).copy()
    support={'islands':len(d),'blocks':int(d.spatial_block.nunique()),'genera':int(genus_count)}
    if len(d)<100 or support['blocks']<20 or genus_count<minimum:
        return {'support':support,'decision':'insufficient support'}
    x=d[fields];std=x.std(ddof=0);use=std[std>1e-10].index
    if 'li' not in use:return {'support':support,'decision':'constant isolation'}
    x=sm.add_constant((x[use]-x[use].mean())/std[use],has_constant='add')
    yy=d[y].to_numpy()
    if np.linalg.matrix_rank(x.to_numpy())<x.shape[1] or np.std(yy)<1e-10:
        return {'support':support,'decision':'rank deficiency or constant outcome'}
    model=sm.OLS(yy,x).fit(cov_type='cluster',cov_kwds={'groups':d.spatial_block},use_t=True)
    lo,hi=model.conf_int().loc['li']
    leave=[]
    for g in d.spatial_block.unique():
        k=d.spatial_block.ne(g)
        if np.linalg.matrix_rank(x.loc[k].to_numpy())==x.shape[1]:
            leave.append(float(np.linalg.lstsq(x.loc[k].to_numpy(),yy[k.to_numpy()],rcond=None)[0][x.columns.get_loc('li')]))
    return {'support':support,'decision':kind,'beta':float(model.params['li']),'ci95':[float(lo),float(hi)],'p':float(model.pvalues['li']),'leave_block_range':[min(leave),max(leave)] if leave else None}
def panel(data,values,geo,rng,kind):
    names=['mean','rao','max_gap_normalized','span']
    # pool is regional observed measured island species, not inferred mainland colonist pool.
    d=data[data.acc.isin(values.index)].copy()
    d['g']=d.acc.str.split().str[0]
    d['v']=d.acc.map(values)
    spp=d[['acc','g','v']].drop_duplicates()
    pools={str(g):s.v.to_numpy(float) for g,s in spp.groupby('g')}
    pools['ALL']=spp.v.to_numpy(float)
    records=[];cache={}
    for island,s in d.groupby('island_id'):
        if len(s)<5 or island not in geo.index:continue
        gsig=tuple((str(g),int(n)) for g,n in s.groupby('g').size().items())
        obs=metric(s.v.to_numpy())[0]
        r={'island_id':island,'n':len(s),'n_genera':s.g.nunique()}
        for k,sig in [('count',(('ALL',len(s)),)),('genus',gsig)]:
            key=(k,sig)
            if key not in cache:
                z=simulate(pools,sig,k=='genus',rng)
                finite=np.isfinite(z).sum(axis=0)
                mu=np.divide(np.nansum(z,axis=0),finite,out=np.full(4,np.nan),where=finite>0)
                sd=np.array([np.nanstd(z[:,j]) if finite[j] else np.nan for j in range(4)])
                cache[key]=(mu,sd,finite)
            mu,sd,finite=cache[key]
            for j,nm in enumerate(names):
                r[nm]=float(obs[j])
                # No inferential slope on deterministic or unstable null distributions.
                r[k+'_'+nm]=float(obs[j]-mu[j]) if finite[j]>=.9*DRAWS and sd[j]>1e-10 else np.nan
        records.append(r)
    base={'species':int(spp.acc.nunique()),'genera':int(spp.g.nunique()),'records':len(d),'islands':d.island_id.nunique(),'eligible_islands':len(records)}
    if not records:return {'coverage':base,'models':{}}
    z=pd.DataFrame(records).set_index('island_id').join(geo,how='inner')
    z['coverage']=z.n/z.n_legume
    base['eligible_blocks']=int(z.spatial_block.nunique());base['coverage_median']=float(z.coverage.median())
    fit={}
    for y in ['mean','rao','max_gap_normalized','span']+[k+'_'+nm for k in ['count','genus'] for nm in names]:
        fit[y]=regression(z,y,20,base['genera'],'regional measured-pool conditional association')
        if 'beta' not in fit[y] and base['genera']>=10 and base['genera']<20 and kind=='visitor':
            fit[y]=regression(z,y,10,base['genera'],'exploratory low-genus support, not primary')
    return {'coverage':base,'models':fit}
def main():
    p=argparse.ArgumentParser()
    for k in ['fd','native','islands','geography','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args()
    o=pd.read_pickle(a.native)
    native=o[o.origin_status.eq('native')].dropna(subset=['acc','wfam']).copy()
    leg=native[native.wfam.eq('Fabaceae')].copy()
    aliases,amb=aliasmap(leg)
    tube,shape=load_keasar(a.fd,aliases);mech=load_mech(a.fd,aliases)
    vs,pins=visitors(a.fd,aliases);rep=vs[vs.groups>=3]
    I=pd.read_csv(a.islands,usecols=['island_id','analysis_regime','spatial_block','area_km2']).drop_duplicates('island_id').set_index('island_id')
    G=pd.read_csv(a.geography,usecols=['island_id','distance_to_continent_km']+PCS).drop_duplicates('island_id').set_index('island_id')
    geo=I.join(G,how='inner').dropna().join(native.groupby('island_id').acc.nunique().rename('n_all')).join(leg.groupby('island_id').acc.nunique().rename('n_legume'))
    geo=geo[geo.area_km2.gt(0)&geo.distance_to_continent_km.ge(0)&geo.n_all.ge(50)&geo.n_legume.ge(5)].copy()
    geo['li']=np.log10(geo.distance_to_continent_km+1);geo['la']=np.log10(geo.area_km2);geo['ln_all']=np.log10(geo.n_all);geo['ln_legume']=np.log10(geo.n_legume)
    data=leg[['island_id','acc']].drop_duplicates()
    out={'source':{'fd':pins,'keasar_sha256':'c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e','ambiguity':amb},'coverage':{},'panels':{}}
    rng=np.random.default_rng(261226)
    for reg,g in geo.groupby('analysis_regime'):
        d=data[data.island_id.isin(g.index)]
        ss=set(d.acc)
        out['coverage'][reg]={'all_species':len(ss),'tube':len(ss&set(tube.index)),'shape':len(ss&set(shape.index)),'mechanisms':len(ss&set(mech.index)),'flag':len(ss&set(shape[shape.eq('Flag')].index)),'visitor':len(ss&set(vs.index)),'visitor_3groups':len(ss&set(rep.index)),'mechanism_visitor_3groups':len(ss&set(mech.index)&set(rep.index))}
        for k,v,kind in [('tube_log1p',tube,'floral'),('external_mean_itd',rep.mean_size,'visitor'),('external_large_fraction',rep.large_fraction,'visitor')]:
            out['panels'][reg+'__'+k]=panel(d,v,g,rng,kind)
    fits=[m for p in out['panels'].values() for m in p['models'].values() if 'p' in m]
    if fits:
        from statsmodels.stats.multitest import multipletests
        for m,q in zip(fits,multipletests([m['p'] for m in fits],method='fdr_bh')[1]):m['q_exploratory']=float(q)
    out['scope']='Regional native (not island verified native). Exact measured carrier roster; regional island pool is observational, not mainland source. Trait associations only; external European visitor phenotypes not local bee availability, no causal claim. Flag not verified keel. Models condition on coverage, area, richness and climate. B v69 prospective analysis, exploratory multiple outcomes.'
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,default=lambda x:x.item(),allow_nan=False)+'\n')
    print('B69_RESULTS',json.dumps({k:v for k,v in out.items() if k!='source'},default=lambda x:x.item(),allow_nan=False),flush=True)
def selftest():
    z=metric([0,0,1,1,2])[0]
    assert np.isclose(z[2],.5) and np.isclose(z[1],np.abs(np.subtract.outer([0,0,1,1,2],[0,0,1,1,2])).mean())
    a=simulate({'g':np.array([0,1,2,3])},[('g',3)],True,np.random.default_rng(1))
    assert a.shape==(DRAWS,4) and np.all(a[:,3]>=2)
    assert name('Trifolium pratense')=='trifolium pratense' and name('Trifolium pratense L.') is None
    print('B69 metric, null and taxonomy fixtures passed',flush=True)
if __name__=='__main__':
    selftest()
    if '--self-test' not in sys.argv:main()
