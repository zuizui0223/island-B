"""Match extant sister tips to source climate/traits without pruning to create sisters."""
import argparse,collections,json,pathlib,sys
import pandas as pd,numpy as np
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v172'))
from matched import c,r,induced,TRAITS,globi_portfolios
from observed import classify
def main(p):
    out=p/'v174/pair_niches';out.mkdir(exist_ok=True)
    a=c.paths(p);a.flower_archive=str(p/'v158_species_links.zip')
    t,_=c.mod.latest.load(a.latest)
    n=pd.read_csv(p/'v161_carrier/native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier/known.csv.gz',dtype={'island_id':str})
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    cases=pd.read_csv(p/'v172_ranges/recon.csv.gz');cases=cases[cases.protocol.isin(['range250','range500'])]
    obs=pd.read_csv(p/'v174/observed/ranges.csv.gz').set_index('case')
    pools={g:set(q.species)&t.byname.keys() for g,q in n.groupby('genus')}
    panels,_,_=r.load_centroids(a,k);cent,meta=panels[500];cent=cent[cent.n_cells.ge(3)];env=meta['env']
    traits,_,_=r.gift.source(a,k);D={}
    for field in TRAITS:
        q=traits[field].copy();q['value']=(q.value-q.value.mean())/q.value.std(ddof=0);D[field]=q[['value']]
    D['structural_all']=pd.concat([D[k].value.rename(k) for k in TRAITS],axis=1).dropna()
    po,_=globi_portfolios(a,k,'any_flower');po=po[po.observed_partner_n.ge(2)&po.observed_study_n.ge(2)]
    guilds=sorted(set(x for a0 in po.guild_portfolio for x in a0))
    D['partner_portfolio']=pd.DataFrame([[float(x in a0)/np.sqrt(len(a0)) for x in guilds] for a0 in po.guild_portfolio],index=po.index,columns=guilds)
    print('sources',len(cent),{k:len(v) for k,v in D.items()},flush=True)
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])];Z=linkage(pdist(xyz),method='complete')
    surv=set(n.island_id);cache={};records=[]
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
        rm=geo.set_index('island_id').region
        nn=n.assign(region=n.island_id.map(rm));ce=cent.assign(region=cent.island_id.map(rm))
        native=nn.groupby(['region','genus']);climate=ce.groupby(['region','genus']);members={i:set(q.island_id)&surv for i,q in geo.groupby('region')}
        for row in cases[cases.protocol.eq('range'+str(dist))].itertuples():
            ri=int(row.island_id.split(':')[1]);g=row.genus;z=native.get_group((ri,g));il={s:i+1 for i,s in enumerate(sorted(members[ri]))}
            local={s:sum(1<<il[i] for i in zz.island_id.unique()) for s,zz in z[z.species.isin(pools[g])].groupby('species')}
            assert len(local)==row.n_species and len(il)+1==row.k
            if g not in cache:cache[g]=[(-1,0,None)]+induced(t,pools[g])
            tree=cache[g];pa,ln,sp=zip(*tree);masks=[local.get(s,0) for s in sp]
            pairs=classify(pa,ln,masks);a0=obs.loc[row.case]
            assert len(pairs)==a0.all_n and sum(x[2] for x in pairs)==a0.all_overlap and sum(x[3] for x in pairs)==a0.all_strict
            if not pairs:continue
            try:cl=climate.get_group((ri,g)).groupby('species')[env].mean()
            except KeyError:cl=pd.DataFrame(columns=env)
            for a1,b,overlap,strict,age in pairs:
                if age<.01:continue
                u,v=sp[a1],sp[b];aa=np.log(2)/10;den=-np.expm1(-aa*age)/aa
                rr=dict(case=row.case,protocol=row.protocol,island_id=row.island_id,genus=g,disjoint=int(not overlap),strict=int(strict),patristic=age,pair_key='|'.join(sorted([u,v])))
                for name,d in [('climate',cl)]+list(D.items()):
                    if u not in d.index or v not in d.index:continue
                    dif=float(np.mean((d.loc[u].to_numpy(float)-d.loc[v].to_numpy(float))**2))
                    rr[name+'_BM']=float(np.log1p(dif/age/.01));rr[name+'_OU10']=float(np.log1p(dif/den/.01))
                records.append(rr)
        print('pairs',dist,len(records),flush=True)
    d=pd.DataFrame(records);d.to_csv(out/'pairs.csv.gz',index=False)
    receipt={}
    for prot,q in d.groupby('protocol'):
        r0={'total_pairs':len(q),'disjoint':int(q.disjoint.sum()),'regions':int(q.island_id.nunique()),'unique_pairs':q.pair_key.nunique(),'axes':{}}
        for name in ['climate']+list(D):
            z=q.dropna(subset=[name+'_BM',name+'_OU10']);r0['axes'][name]={'rows':len(z),'disjoint':int(z.disjoint.sum()),'regions':int(z.island_id.nunique()),'unique_pairs':z.pair_key.nunique()}
        receipt[prot]=r0
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',type=pathlib.Path,required=True);a=p.parse_args();main(a.private)
