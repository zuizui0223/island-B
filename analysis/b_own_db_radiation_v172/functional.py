"""Broader functional-only regional roster; no climate response claimed for these groups."""
import argparse,collections as C,json,pathlib,pickle,sys
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
from matched import c,r,induced,TRAITS,globi_portfolios
from replay import run,OLD
def main(p,exe):
    a=c.paths(p);a.flower_archive=str(p/'v158_species_links.zip');dest=p/'v172_functional';dest.mkdir(exist_ok=True)
    t,_=c.mod.latest.load(a.latest)
    n=pd.read_csv(p/'v161_carrier/native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier/known.csv.gz',dtype={'island_id':str});end=k[k.is_endemic.eq(1)]
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    b=pd.read_csv(p/'v171_regional/recon.csv.gz');b=b[b.protocol.isin(['primary250','distance500'])].drop(columns=OLD).set_index(['island_id','genus'])
    pools={g:set(q.species)&t.byname.keys() for g,q in n.groupby('genus')}
    occur={s:set(q.island_id) for s,q in n.groupby('species')};surv=set(n.island_id)
    traits,audit,_=r.gift.source(a,k);D={}
    for field in TRAITS:
        q=traits[field].copy();q['value']=(q.value-q.value.mean())/q.value.std(ddof=0);D[field]=q
    D['structural_all']=pd.concat([D[k].value.rename(k) for k in TRAITS],axis=1).dropna()
    D['structural_all']['refs']=pd.concat([D[k].refs.rename(k) for k in TRAITS],axis=1).min(axis=1)
    po,_=globi_portfolios(a,k,'any_flower');po=po[po.observed_partner_n.ge(2)&po.observed_study_n.ge(2)]
    guilds=sorted(set(x for a0 in po.guild_portfolio for x in a0))
    P=pd.DataFrame([[float(x in a0)/np.sqrt(len(a0)) for x in guilds] for a0 in po.guild_portfolio],index=po.index,columns=guilds)
    P['refs']=po.observed_study_n;D['partner_portfolio']=P
    print('traits', {key:len(q) for key,q in D.items()},flush=True);traitsets={key:set(q.index) for key,q in D.items()}
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    records=[];stats={};reject=C.Counter();aud=C.Counter();out=open(dest/'cases.txt','w')
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance');rm=geo.set_index('island_id').region
        nn=n.assign(region=n.island_id.map(rm));ee=end.assign(region=end.island_id.map(rm))
        ng={key:q for key,q in nn.groupby(['region','genus'])};byis={i:set(q.island_id) for i,q in geo.groupby('region')};be={i:set(q.species) for i,q in ee.groupby('region')}
        for (reg,g),info in b[b.protocol.eq('primary250' if dist==250 else 'distance500')].iterrows():
            rid=int(reg.split(':')[1]);key=(rid,g);z=ng[key];pool=pools[g];members=byis[rid];il={s:i+1 for i,s in enumerate(sorted(members&surv))}
            allsp=set(z.species)&pool;assert len(allsp)==info.n_species and len(il)+1==info.k
            candidate={axis:allsp&ts for axis,ts in traitsets.items() if len(allsp&ts)>=3}
            if not candidate:continue
            strict={s for s in be.get(rid,set()) if occur[s]<=members};local={s:tuple(il[i] for i in zz.island_id.unique()) for s,zz in z[z.species.isin(allsp)].groupby('species')}
            for axis,sp0 in candidate.items():
                sp=sorted(sp0);tr=D[axis];ids=[t.byname[s] for s in sp];pat,age,L,u=t.matrix(ids)
                if age<=.01 or np.min(pat[np.triu_indices(len(sp),1)])<.01 or L<=0:reject[axis+'_distance']+=1;continue
                ty=tr.loc[sp].drop(columns='refs').to_numpy();fs=r.contrast_stats(pat,ty)
                if fs is None:reject[axis+'_covariance']+=1;continue
                rr=dict(info.to_dict(),island_id=reg,genus=g,axis=axis,protocol=f'functional_only_{axis}_{dist}',n_species=len(sp),endemic_n_matched=len(set(sp)&strict),trait_coverage=len(sp)/len(local),crown_age=np.log(age),tip_tree_length=L,functional_disparity=float(np.log1p(2*np.var(ty,axis=0,ddof=1).sum())),log_trait_refs=float(np.log1p(tr.loc[sp,'refs']).mean()))
                for label,j in [('BM',0),('OU10',r.FIX)]:rr['functional_'+label]=float(r.lograte(r.rate(fs[j])))
                lc={s:local[s] for s in sp};masks={s:sum(1<<i for i in ii)|int(not occur[s]<=members) for s,ii in lc.items()};tree=induced(t,pool-(set(local)-sp0))
                rr['occupied_islands']=len(set(i for ii in lc.values() for i in ii));rr['stat_key']=len(stats);stats[len(stats)]={'functional':fs};rr['case']=len(records);rr['old_case']=int(info.case)
                out.write(f'{rr["case"]} {len(tree)+1} {len(il)+1} 0 .05 .05\n-1 0 0\n')
                out.writelines(f'{pa} {length:.12g} {0 if s is None else masks.get(s,1)}\n' for pa,length,s in tree)
                records.append(rr);aud[f'{axis}_{dist}']+=1
        print('matched',dist,dict(aud),flush=True)
    out.close()
    with open(dest/'stats.pkl','wb') as f:pickle.dump(stats,f,protocol=4)
    (dest/'source_receipt.json').write_text(json.dumps({'trait_audit':audit,'trait_species':{k:len(q) for k,q in D.items()},'partner_guild_dimensions':len(guilds),'rejected':dict(reject),'matched_cases':dict(aud)},indent=2))
    run(exe,dest,pd.DataFrame(records))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True,type=pathlib.Path);p.add_argument('--exe',required=True,type=pathlib.Path);a=p.parse_args();main(a.private,a.exe)
