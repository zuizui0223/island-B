"""v166 rebuild from full owner ledger: do not gate rate carriers on prior biotic coverage."""
import pathlib,sys,argparse,json
import numpy as np,pandas as pd
ROOT=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'b_own_db_radiation_v162'))
import moderation as mod
r=mod.r
K=['island_id','genus']
GEO=['area','outer_gap','inner_gap','neighbor_area_250','within_relief','within_fragment','within_climate']
ADJ=r.v.b.PC+['abs_lat','effort','status_coverage','log_native_other']
RATE_ADJ=['coordinate_coverage','log_pool','mean_log_cells','tree_coverage']
def paths(p):
    return argparse.Namespace(**{k:str(p/v) for k,v in dict(status='chapter1_status_flora.csv.gz',traits='master.zip',geo='corrected_geo.csv',raster='island_raster_metrics_v1461.csv.gz',effort='effort.csv',key='v155_recipient_key.pem',sealed_zip='v157_centroid_sealed.zip',recovery_zip='v157_centroid_recovery.zip',raster_archive='v1461_geo.zip',latest='v160_carruthers_tree.zip',gift='v159_gift_structural.zip').items()})
def supp(d):
    return {'rows':len(d),'islands':int(d.island_id.nunique()),'genera':int(d.genus.nunique()),'blocks':int(d.block.nunique()),'species_island_rows':int(d.n_species.sum()),'endemic_species_island_rows':int(d.endemic_n_matched.sum())}
def main(p):
    a=paths(p);s,known,c,T,g=r.f.load_public_own(a)
    # Native count unknown endemism retained only in nonfocal contextual denominator.
    n=s[s.origin_status.eq('native')][['island_id','species','genus']]
    total=n.groupby('island_id').size();focal=n.groupby(K).size()
    def attach(d):
        d=d.merge(g,on='island_id',validate='many_to_one')
        d['log_native_other']=np.log1p(d.island_id.map(total)-focal.reindex(pd.MultiIndex.from_frame(d[K])).fillna(0).to_numpy())
        return d
    dest=p/'v166_carrier';dest.mkdir(exist_ok=True)
    out={'native_rows':len(n),'native_species':int(n.species.nunique()),'native_islands':int(n.island_id.nunique()),'known_rows':len(known),'known_species':int(known.species.nunique()),'known_islands':int(known.island_id.nunique()),'known_endemic_rows':int(known.is_endemic.sum()),'known_endemic_species':int(known[known.is_endemic.eq(1)].species.nunique()),'panels':[]}
    def save(name,d,y,x,kind):
        d=d.replace([np.inf,-np.inf],np.nan).dropna(subset=x+y+['block','group','genus']).copy()
        # No biotic coverage filter here, and retain single-island genera for coverage accounting.
        d.to_csv(dest/(name+'.csv.gz'),index=False)
        rec={'axis':name,'kind':kind,'y':y,'x':x,'pre_genus_gate':supp(d),'repeated_genus_gate':supp(r.v.clean(d,y,x))}
        out['panels'].append(rec);print(rec,flush=True)
        (dest/'receipt.json').write_text(json.dumps(out,indent=2))
    q=attach(r.f.mk_full(c))
    save('full_ledger_counts',q,['endemic_full','native_full'],GEO+ADJ,'count')
    panels,_,_=r.load_centroids(a,known);cent,m=panels[500];cent=cent[cent.n_cells.ge(3)].copy()
    q,_=r.j.build(cent,m['env'],c,(),3);q=attach(q)
    # No former Bombus or reported plant guild background prerequisite.
    x0=GEO+ADJ+['coordinate_coverage','log_pool','mean_log_cells']
    q=q.replace([np.inf,-np.inf],np.nan).dropna(subset=x0+['block','group','genus','raw','excess'])
    base=cent.merge(q[K],on=K,validate='many_to_one')
    ctx=q[K+['block','group']+[x for x in x0 if x!='mean_log_cells']].copy()
    op,_=r.ra.opportunity(a,m['sd'])
    z=r.ra.endpoints(q.merge(op,on='island_id',validate='many_to_one'))
    save('undated_climate',z,['endemic','raw','raster_excess_absolute'],x0,'disparity')
    tree,_=mod.latest.load(a.latest);D,aud,_=r.gift.source(a,known)
    for axis in ['coordinate_only','height_max','seed_mass_mean','SLA_mean']:
        tr=None if axis=='coordinate_only' else D[axis].copy()
        if tr is not None:tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
        z,_,_=r.build(tree,base,set(tree.byname),axis,tr,ctx,op,m['env'],x0)
        xx=GEO+ADJ+RATE_ADJ+(['trait_coverage','log_trait_refs'] if tr is not None else [])
        yy=['split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10']+(['functional_BM','functional_OU10'] if tr is not None else [])
        save(axis,z,yy,xx,'dated')
    # Nominal pollination guild: matched species for every response; separate from visitor guild FD.
    b=base.merge(T['reported'][['pollination_guild']],left_on='species',right_index=True,how='left',validate='many_to_one')
    z,_=mod.dated_carrier(tree,b,ctx,op,m['env'],x0)
    save('reported_guild',z,['split_density','climate_BM','climate_OU10','climate_relative_BM','climate_relative_OU10','guild_BM','guild_OU10'],GEO+ADJ+RATE_ADJ+['trait_coverage'],'dated')
    zz,_=r.j.build(b,m['env'],c,('pollination_guild',),3);zz=attach(zz).merge(op,on='island_id',validate='many_to_one')
    zz=r.ra.endpoints(zz)
    save('undated_guild',zz,['endemic','raw','raster_excess_absolute','functional'],x0+['trait_coverage'],'disparity')
    # Add non-phylogenetic continuous trait disparity on all observed species with trait.
    for axis in ['height_max','seed_mass_mean','SLA_mean']:
        tr=D[axis].copy();tr['value']=(tr.value-tr.value.mean())/tr.value.std(ddof=0)
        b=base.merge(tr[['value','refs']],left_on='species',right_index=True,how='inner',validate='many_to_one')
        zz,_=r.j.build(b,m['env'],c,(),3)
        t=b.groupby(K).agg(functional=('value',lambda x:2*x.var(ddof=1)),log_trait_refs=('refs',lambda x:np.log1p(x).mean())).reset_index()
        orig=base.groupby(K).size().rename('all_coord').reset_index()
        zz=attach(zz.merge(t,on=K,validate='one_to_one').merge(orig,on=K,validate='one_to_one')).merge(op,on='island_id',validate='many_to_one')
        zz['coordinate_coverage']=zz.all_coord/zz.known_n;zz['trait_coverage']=zz.n_species/zz.all_coord
        zz=r.ra.endpoints(zz)
        save('undated_'+axis,zz,['endemic','raw','raster_excess_absolute','functional'],x0+['trait_coverage','log_trait_refs'],'disparity')
    (dest/'receipt.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--private',required=True);main(pathlib.Path(p.parse_args().private))
