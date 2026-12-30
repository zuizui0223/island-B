"""Owner-local frozen priority roster; species and island rows remain private."""
import argparse,hashlib,json,pathlib
import numpy as np,pandas as pd
from trait_ontology import load_centroids,source_traits,globi_portfolios,f,j,v,KEYS
def main(a):
    s,known,c,T,g=f.load_public_own(a);panels,rr,meta=load_centroids(a,known)
    cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=j.build(cent,m['env'],c,(),3);q=f.attach(q,g,s,T['reported']);xs=[k for z in v.GROUPS.values() for k in z]+v.BASE
    q=v.clean(q,['endemic','raw','excess'],xs);assert len(q)==1858
    roster=cent.merge(q[KEYS],on=KEYS,validate='many_to_one')
    base=roster.merge(T['reported'],left_on='species',right_index=True,how='left',validate='many_to_one')
    new,aud=source_traits(a.traits);base=base.merge(new.add_prefix('direct_'),left_on='species',right_index=True,how='left',validate='many_to_one')
    gg,r=globi_portfolios(a,known,'any_flower');base=base.merge(gg,left_on='species',right_index=True,how='left',validate='many_to_one')
    cols=['pollination_guild','flower_color','flower_shape','self_incompatibility','mating_system','direct_sex_system','direct_pollen_vector_mode','guild_portfolio']
    ed=base[base.is_endemic.eq(1)].copy();assert len(ed)==622
    for k in cols:ed[k+'_missing']=ed[k].isna()
    flags=[k+'_missing' for k in cols]
    # Target by number of observed endemic species-island records and absent
    # evidence axes, never model coefficient or observed climate disparity.
    t=ed.groupby('species').agg(n_endemic_island_rows=('island_id','size'),**{k:(k,'first') for k in flags}).reset_index()
    t['n_missing_axes']=t[flags].sum(axis=1);t=t.sort_values(['n_endemic_island_rows','n_missing_axes','species'],ascending=[False,False,True])
    t.to_csv(a.private_out,index=False)
    audit={'scope':'Fixed endogenous target roster; exact species only. Number of missing axes and repeated endemic island records used as outcome-independent acquisition priority; no private names published. Newly available source-native axes count separately. Global partner portfolio is not same as legacy guild trait.','species_island_rows':len(ed),'distinct_endemic_species':len(t),'missing_by_axis':{k:{'rows':int(ed[k+'_missing'].sum()),'species':int(t[k+'_missing'].sum())} for k in cols},'new_source_native_sex_system_with_no_legacy_guild_rows':int((ed.direct_sex_system.notna()&ed.pollination_guild.isna()).sum()),'global_partner_portfolio_with_no_legacy_guild_rows':int((ed.guild_portfolio.notna()&ed.pollination_guild.isna()).sum()),'priority_sha256':hashlib.sha256(pathlib.Path(a.private_out).read_bytes()).hexdigest()}
    pathlib.Path(a.output).write_text(json.dumps(audit,indent=2,allow_nan=False))
    print(json.dumps(audit,allow_nan=False))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['status','traits','geo','raster','effort','key','sealed-zip','recovery-zip','flower-archive','private-out','output']:p.add_argument('--'+k,required=True)
    main(p.parse_args())
