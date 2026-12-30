"""Same-species regional ancestral range and dated climate/functional contrasts."""
import argparse,collections as C,json,pathlib,pickle,sys
import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage,fcluster
from scipy.spatial.distance import pdist
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v171'))
from reconstruct import induced,c
from replay import run,OLD
from trait_ontology import globi_portfolios
r=c.r
TRAITS=['height_max','seed_mass_mean','SLA_mean']
def main(p,exe):
    a=c.paths(p);a.flower_archive=str(p/'v158_species_links.zip')
    dest=p/'v172_matched';dest.mkdir(exist_ok=True)
    t,_=c.mod.latest.load(a.latest)
    n=pd.read_csv(p/'v161_carrier/native.csv.gz',dtype={'island_id':str})
    k=pd.read_csv(p/'v161_carrier/known.csv.gz',dtype={'island_id':str})
    end=k[k.is_endemic.eq(1)]
    geo=pd.read_csv(p/'corrected_geo.csv',dtype={'island_id':str})
    base=pd.read_csv(p/'v171_regional/recon.csv.gz')
    base=base[base.protocol.isin(['climate250','climate500'])].drop(columns=OLD).set_index(['island_id','genus'])
    pools={g:set(q.species)&t.byname.keys() for g,q in n.groupby('genus')}
    occur={s:set(q.island_id) for s,q in n.groupby('species')};surv=set(n.island_id)
    panels,_,_=r.load_centroids(a,k);cent,meta=panels[500];cent=cent[cent.n_cells.ge(3)];env=meta['env']
    traits,audit,_=r.gift.source(a,k)
    D={}
    for field in TRAITS:
        q=traits[field].copy();q['value']=(q.value-q.value.mean())/q.value.std(ddof=0);D[field]=q
    D['structural_all']=pd.concat([D[k].value.rename(k) for k in TRAITS],axis=1).dropna()
    D['structural_all']['refs']=pd.concat([D[k].refs.rename(k) for k in TRAITS],axis=1).min(axis=1)
    # Hellinger coordinates of documented positive flower-partner guild sets;
    # not frequency/efficacy or inferred local interaction. Require 2 visitors and studies.
    po,_=globi_portfolios(a,k,'any_flower');po=po[po.observed_partner_n.ge(2)&po.observed_study_n.ge(2)]
    guilds=sorted(set(x for a0 in po.guild_portfolio for x in a0))
    P=pd.DataFrame([[float(x in a0)/np.sqrt(len(a0)) for x in guilds] for a0 in po.guild_portfolio],index=po.index,columns=guilds)
    P['refs']=po.observed_study_n;D['partner_portfolio']=P
    print('traits', {k:len(q) for k,q in D.items()},'centroids',len(cent),flush=True)
    rad=np.deg2rad(geo[['island_latitude','island_longitude']].to_numpy());xyz=np.c_[np.cos(rad[:,0])*np.cos(rad[:,1]),np.cos(rad[:,0])*np.sin(rad[:,1]),np.sin(rad[:,0])]
    Z=linkage(pdist(xyz),method='complete')
    records=[];stats={};reject=C.Counter();aud=C.Counter();out=open(dest/'cases.txt','w')
    for dist in [250,500]:
        geo['region']=fcluster(Z,2*np.sin(dist/6371/2),criterion='distance')
        rm=geo.set_index('island_id').region
        nn=n.assign(region=n.island_id.map(rm));ee=end.assign(region=end.island_id.map(rm));ce=cent.assign(region=cent.island_id.map(rm))
        ng={key:q for key,q in nn.groupby(['region','genus'])};cg={key:q for key,q in ce.groupby(['region','genus'])}
        byis={i:set(q.island_id) for i,q in geo.groupby('region')};be={i:set(q.species) for i,q in ee.groupby('region')}
        for (reg,g),info in base[base.protocol.eq('climate'+str(dist))].iterrows():
            rid=int(reg.split(':')[1]);key=(rid,g);z=ng[key];qc=cg[key];pool=pools[g];members=byis[rid]
            il={s:i+1 for i,s in enumerate(sorted(members&surv))}
            assert len(il)+1==info.k
            strict={s for s in be.get(rid,set()) if occur[s]<=members}
            local={s:tuple(il[i] for i in zz.island_id.unique()) for s,zz in z[z.species.isin(pool)].groupby('species')}
            cd=qc.groupby('species')[env].mean();sp0=set(local)&set(cd.index)
            assert len(sp0)==info.n_species and len(sp0&strict)==info.endemic_n_matched
            disp=float(2*np.var(cd.loc[sorted(sp0)].to_numpy(),axis=0,ddof=1).sum());assert np.isclose(np.log1p(disp),info.climate_absolute)
            op=np.expm1(info.within_climate);assert op>0
            for axis in ['coordinate_only']+list(D):
                tr=D.get(axis);sp=sorted(sp0 if tr is None else sp0&set(tr.index))
                if len(sp)<3:reject[axis+'_lt3']+=1;continue
                ids=[t.byname[s] for s in sp];pat,age,L,u=t.matrix(ids)
                if age<=.01 or np.min(pat[np.triu_indices(len(sp),1)])<.01 or L<=0:
                    reject[axis+'_distance']+=1;continue
                cy=cd.loc[sp].to_numpy();cs=r.contrast_stats(pat,cy)
                if cs is None:reject[axis+'_covariance']+=1;continue
                m={'climate':cs}
                rr=dict(info.to_dict(),island_id=reg,genus=g,axis=axis,protocol=f'{axis}_{dist}',n_species=len(sp),endemic_n_matched=len(set(sp)&strict),coordinate_coverage=len(sp0)/len(local),trait_coverage=len(sp)/len(sp0),crown_age=np.log(age),tip_tree_length=L,climate_absolute=np.log1p(2*np.var(cy,axis=0,ddof=1).sum()),climate_relative=np.log1p(np.var(cy,axis=0,ddof=1).sum()/op))
                for label,j in [('BM',0),('OU10',r.FIX)]:
                    val=r.rate(cs[j]);rr['climate_'+label]=float(r.lograte(val));rr['climate_relative_'+label]=float(r.lograte(val/op))
                if tr is not None:
                    ty=tr.loc[sp].drop(columns='refs').to_numpy();fs=r.contrast_stats(pat,ty)
                    if fs is None:reject[axis+'_trait_covariance']+=1;continue
                    m['functional']=fs
                    rr['functional_disparity']=float(np.log1p(2*np.var(ty,axis=0,ddof=1).sum()))
                    rr['log_trait_refs']=float(np.log1p(tr.loc[sp,'refs']).mean())
                    for label,j in [('BM',0),('OU10',r.FIX)]:rr['functional_'+label]=float(r.lograte(r.rate(fs[j])))
                # Background outside-observed native congeners retained; omitted local taxa removed,
                # never relabeled outside. All rate outcomes and observed local range tips match.
                lc={s:local[s] for s in sp};other={s for s in lc if not occur[s]<=members}
                masks={s:sum(1<<i for i in ii)|int(s in other) for s,ii in lc.items()}
                tree=induced(t,pool-(set(local)-set(sp)))
                rr['occupied_islands']=len(set(i for ii in lc.values() for i in ii))
                rr['stat_key']=len(stats);stats[len(stats)]=m
                rr['case']=len(records);rr['old_case']=int(info.case)
                out.write(f'{rr["case"]} {len(tree)+1} {len(il)+1} 0 .05 .05\n-1 0 0\n')
                out.writelines(f'{pa} {length:.12g} {0 if s is None else masks.get(s,1)}\n' for pa,length,s in tree)
                records.append(rr);aud[f'{axis}_{dist}']+=1
        print('matched',dist,dict(aud),flush=True)
    out.close()
    with open(dest/'stats.pkl','wb') as f:pickle.dump(stats,f,protocol=4)
    (dest/'source_receipt.json').write_text(json.dumps({'trait_audit':audit,'trait_species':{k:len(q) for k,q in D.items()},'partner_guild_dimensions':len(guilds),'rejected':dict(reject),'matched_cases':dict(aud),'half_life_grid':r.HL},indent=2))
    run(exe,dest,pd.DataFrame(records))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True,type=pathlib.Path);p.add_argument('--exe',required=True,type=pathlib.Path);a=p.parse_args();main(a.private,a.exe)
